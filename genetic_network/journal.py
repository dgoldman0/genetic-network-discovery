"""A separate, transactional history of local work for each public panel release."""
from contextlib import closing, contextmanager
from hashlib import sha256
from pathlib import Path
import sqlite3

from .model import decode, encode, require
from .observations import stored_decision


class Journal:
    def __init__(self, db, panel, *, readonly=False):
        self.panel, self.db = panel, db
        if not readonly:
            db.execute("CREATE TABLE IF NOT EXISTS release (digest TEXT PRIMARY KEY)")
            db.execute("""CREATE TABLE IF NOT EXISTS tasks (
                request TEXT PRIMARY KEY, basis TEXT NOT NULL, evidence TEXT, digest TEXT)""")
        rows = db.execute("SELECT digest FROM release").fetchall()
        if not rows and not readonly:
            db.execute("INSERT INTO release VALUES (?)", (panel.digest,))
        else:
            require(rows == [(panel.digest,)], "Different panel release. Use a separate database.")

    def issue(self, request, basis):
        self.db.execute("INSERT OR IGNORE INTO tasks(request, basis) VALUES (?,?)",
                        (request, encode(basis)))

    def receive(self, data):
        require(isinstance(data, dict) and "observation" not in data,
                "Whole-pair files require the observation reader")
        return self._receive(data)

    def receive_observation(self, request, text):
        return self._receive(dict(request=request, observation=text))

    def _receive(self, data):
        request = data["request"]
        row = self.db.execute("SELECT evidence FROM tasks WHERE request=?", (request,)).fetchone()
        require(row is not None, "Unknown or unissued request")
        decision = stored_decision(self.panel, data)
        content = encode(data)
        if row[0] is not None:
            require(row[0] == content, "Conflicting return for a completed request")
            return decision
        self.db.execute("UPDATE tasks SET evidence=?, digest=? WHERE request=?",
                        (content, sha256(content.encode()).hexdigest(), request))
        return decision

    def load(self, cache=None):
        """Check stored bytes each round. Reuse parsed decisions within one search."""
        pending, decisions = [], {}
        for key, data, digest in self.db.execute("SELECT request,evidence,digest FROM tasks ORDER BY rowid"):
            require(key in self.panel.candidates, "Unknown request in history")
            if data is None:
                require(digest is None, "Missing returned evidence")
                pending.append(key)
            else:
                require(sha256(data.encode()).hexdigest() == digest, "Modified evidence")
                if cache is not None and (key,digest) in cache:
                    decisions[key] = cache[key,digest]
                    continue
                raw = decode(data)
                require(raw["request"] == key, "Evidence belongs to a different request")
                decisions[key] = stored_decision(self.panel, raw)
                if cache is not None:
                    cache[key,digest] = decisions[key]
        return pending, decisions


def snapshot(path, panel):
    """Read committed evidence without issuing work or creating a register."""
    if path is None:
        return [], {}
    uri = Path(path).resolve().as_uri()+"?mode=ro"
    with closing(sqlite3.connect(uri, uri=True)) as db:
        db.execute("BEGIN")
        return Journal(db, panel, readonly=True).load()


@contextmanager
def transaction(path, panel):
    if path is not None:
        Path(path).parent.mkdir(exist_ok=True, parents=True)
    with closing(sqlite3.connect(path if path is not None else ":memory:")) as db, db:
        db.execute("BEGIN IMMEDIATE")
        yield Journal(db, panel)
