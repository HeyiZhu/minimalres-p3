"""Read a native BP3 inspection with the Bockstein records indexed on disk."""

from array import array
import codecs
from collections import defaultdict
import json
import mmap
from pathlib import Path
import re


class _Cursor:
    """Walk a UTF-8 JSON file while keeping byte positions for individual values."""

    chunk_size = 256 * 1024
    whitespace = re.compile(r"[ \n\r\t]*")

    def __init__(self, source):
        self.source = source
        self.decoder = json.JSONDecoder()
        self.offset = self.limit = self.index = 0
        self.text = ""
        self.ascii = True

    def fill(self, size):
        self.limit = min(len(self.source), self.offset + size)
        raw = self.source[self.offset:self.limit]
        self.text, _ = codecs.utf_8_decode(raw, "strict", self.limit == len(self.source))
        self.index = 0
        self.ascii = self.text.isascii()

    def advance(self, end):
        self.offset += end - self.index if self.ascii else len(self.text[self.index:end].encode("utf-8"))
        self.index = end

    def peek(self):
        while self.offset < len(self.source):
            if self.index == len(self.text):
                self.fill(self.chunk_size)
            self.advance(self.whitespace.match(self.text, self.index).end())
            if self.index < len(self.text):
                return self.text[self.index]
        return ""

    def expect(self, char):
        if self.peek() != char:
            raise ValueError(f"expected {char!r} at JSON byte {self.offset}")
        self.advance(self.index + 1)

    def value(self):
        if not self.peek():
            raise ValueError("unexpected end of inspection JSON")
        while True:
            try:
                value, end = self.decoder.raw_decode(self.text, self.index)
                continues = (isinstance(value, (float, int)) and not isinstance(value, bool)
                             and self.text[end:end+1] in (".", "e", "E"))
                if self.limit == len(self.source) or (end < len(self.text) and not continues):
                    self.advance(end)
                    return value
                if continues and end < len(self.text)-2:
                    raise ValueError(f"invalid JSON number at byte {self.offset}")
            except json.JSONDecodeError as exc:
                if self.limit == len(self.source) or (
                    not exc.msg.startswith("Unterminated string") and exc.pos < len(self.text) - 8
                ):
                    raise ValueError(f"invalid inspection JSON near byte {self.offset}: {exc.msg}") from exc
            self.fill(max(self.chunk_size, 2 * (self.limit - self.offset)))

    def members(self, opening, closing):
        self.expect(opening)
        if self.peek() != closing:
            while True:
                yield
                if self.peek() != ",":
                    break
                self.expect(",")
        self.expect(closing)

    def keys(self):
        seen = set()
        for _ in self.members("{", "}"):
            key = self.value()
            if not isinstance(key, str) or key in seen:
                raise ValueError(f"invalid or duplicate inspection JSON key {key!r}")
            seen.add(key)
            self.expect(":")
            yield key


class LargeInspection:
    """Index table entries in the original immutable file. Use as a context manager.

    core contains the native inspection with empty table entry lists. slice(t)
    supplies the full homogeneous complex and its witnesses at internal t.
    table_entries(s) iterates the complete table in native order.
    """

    def __init__(self, path):
        self.path = Path(path)

    def __enter__(self):
        with self.path.open("rb") as stream:
            self._source = mmap.mmap(stream.fileno(), 0, access=mmap.ACCESS_READ)
        try:
            self._index()
        except BaseException:
            self._source.close()
            raise
        return self

    def __exit__(self, *exc):
        self._source.close()

    def _index(self):
        reader = _Cursor(self._source)
        self.core = {}
        self._tables = {}
        for key in reader.keys():
            if key == "bockstein_tables":
                self.core[key] = [self._read_table(reader) for _ in reader.members("[", "]")]
            elif key in ("cochains", "differentials"):
                self.core[key] = [reader.value() for _ in reader.members("[", "]")]
            else:
                self.core[key] = reader.value()
        if reader.peek() or self.core.get("schema_version") != 1 or self.core.get("prime") != 3:
            raise ValueError("expected one complete version-1 BP3 inspection")
        self._basis = defaultdict(list)
        self._rows = defaultdict(list)
        degree_by_index = {}
        level_indices = {}
        for block in self.core["cochains"]:
            level = block["s"]
            if level in level_indices:
                raise ValueError(f"duplicate cochain level {level}")
            indices = level_indices[level] = set()
            for item in block["basis"]:
                internal_t = item["internal_t"]
                index = item["index"]
                if index in indices:
                    raise ValueError(f"duplicate primitive index {index} at s={level}")
                indices.add(index)
                self._basis[level, internal_t].append(item)
                degree_by_index[level, index] = internal_t
        self.degrees = sorted({internal_t for _, internal_t in self._basis})
        for block in self.core["differentials"]:
            level = block["source_s"]
            indices = set()
            for row in block["rows"]:
                index = row["source_index"]
                internal_t = degree_by_index[level, index]
                if index in indices:
                    raise ValueError(f"duplicate differential row {index} at s={level}")
                indices.add(index)
                self._rows[level, internal_t].append(row)
            if indices != level_indices[level]:
                raise ValueError(f"missing differential rows at s={level}")
        for level, (_, by_degree) in self._tables.items():
            if any((level, internal_t) not in self._basis for internal_t in by_degree):
                raise ValueError(f"Bockstein records outside the primitive cochain degrees at s={level}")

    def _read_table(self, reader):
        offsets = array("Q")
        by_degree = defaultdict(lambda: array("I"))
        table = {}
        for key in reader.keys():
            if key != "entries":
                table[key] = reader.value()
                continue
            table[key] = []
            for _ in reader.members("[", "]"):
                reader.peek()
                start = reader.offset
                entry = reader.value()
                internal_t = entry["internal_t"]
                if type(internal_t) is not int:
                    raise ValueError("a Bockstein record lacks its internal degree")
                by_degree[internal_t].append(len(offsets) // 2)
                offsets.extend((start, reader.offset))
        level = table["s"]
        if level in self._tables or "entries" not in table:
            raise ValueError(f"duplicate or incomplete Bockstein table at s={level}")
        self._tables[level] = offsets, by_degree
        return table

    def table_entries(self, s, internal_t=None):
        """Iterate the saved records in one table, optionally at a single t."""
        offsets, by_degree = self._tables[s]
        positions = range(len(offsets) // 2) if internal_t is None else by_degree.get(internal_t, ())
        for index in positions:
            yield json.loads(self._source[offsets[2*index]:offsets[2*index + 1]])

    def table_entry_count(self, s, internal_t=None):
        offsets, by_degree = self._tables[s]
        return len(offsets) // 2 if internal_t is None else len(by_degree.get(internal_t, ()))

    def slice(self, t, include_tables=True):
        return {
            **self.core,
            "cochains": [{**block, "basis": self._basis.get((block["s"], t), [])}
                         for block in self.core["cochains"]],
            "differentials": [{**block, "rows": self._rows.get((block["source_s"], t), [])}
                              for block in self.core["differentials"]],
            "bockstein_tables": [{**table, "entries": list(self.table_entries(table["s"], t)) if include_tables else []}
                                 for table in self.core.get("bockstein_tables", [])],
        }
