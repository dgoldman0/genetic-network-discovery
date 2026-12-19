"""A separate, transactional history of local work for each public panel release."""
from contextlib import closing, contextmanager
from hashlib import sha256
from pathlib import Path
import sqlite3

from .model import decode, encode, require
from .review import assess


class Journal:
    def __init__(self, db, panel):
        self.panel, self.db = panel, db
        db.execute("CREATE TABLE IF NOT EXISTS release (digest TEXT PRIMARY KEY)")
        db.execute("""CREATE TABLE IF NOT EXISTS tasks (
            request TEXT PRIMARY KEY, basis TEXT NOT NULL, evidence TEXT, digest TEXT)""")
        rows = db.execute("SELECT digest FROM release").fetchall()
        if not rows:
            db.execute("INSERT INTO release VALUES (?)", (panel.digest,))
        else:
            require(rows == [(panel.digest,)], "Different panel release. Use a separate database.")

    def issue(self, request, basis):
        self.db.execute("INSERT OR IGNORE INTO tasks(request, basis) VALUES (?,?)",
                        (request, encode(basis)))

    def receive(self, data):
        request = data["request"]
        row = self.db.execute("SELECT evidence FROM tasks WHERE request=?", (request,)).fetchone()
        require(row is not None, "Unknown or unissued request")
        assess(self.panel, data)
        content = encode(data)
        if row[0] is not None:
            require(row[0] == content, "Conflicting return for a completed request")
            return
        self.db.execute("UPDATE tasks SET evidence=?, digest=? WHERE request=?",
                        (content, sha256(content.encode()).hexdigest(), request))

    def load(self):
        pending, decisions = [], {}
        for key, data, digest in self.db.execute("SELECT request,evidence,digest FROM tasks ORDER BY rowid"):
            require(key in self.panel.candidates, "Unknown request in history")
            if data is None:
                require(digest is None, "Missing returned evidence")
                pending.append(key)
            else:
                require(sha256(data.encode()).hexdigest() == digest, "Modified evidence")
                raw = decode(data)
                require(raw["request"] == key, "Evidence belongs to a different request")
                decisions[key] = assess(self.panel, raw)
        return pending, decisions


@contextmanager
def transaction(path, panel):
    if path is not None:
        Path(path).parent.mkdir(exist_ok=True, parents=True)
    with closing(sqlite3.connect(path if path is not None else ":memory:")) as db, db:
        db.execute("BEGIN IMMEDIATE")
        yield Journal(db, panel)
