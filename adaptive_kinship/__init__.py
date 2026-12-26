"""Pairwise autosomal screening with panel-specific background estimates."""
from hashlib import sha256
from pathlib import Path

__version__ = "0.3.0"

# Origin of the embedded two-state model. Neither source is required at runtime.
PILOT_HASH = "b10a8747538d22e7943730a2867d74466f26f1307fea8842ad7191d83f4190ab"
SOURCE_REVISION = "4a68a9e15f4f22676a75760375e699677a86081b"


def _implementation():
    """Bind checkpoints to every Python and native source in the package."""
    folder = Path(__file__).parent
    sources = sorted(p for p in folder.iterdir() if p.suffix in (".py", ".c", ".cpp", ".hip"))
    rows = (f"{p.name}\t{sha256(p.read_bytes()).hexdigest()}\n" for p in sources)
    manifest = ("file\tsha256\n" + "".join(rows)).encode()
    if __name__ == "__main__":
        # Print a fresh manifest without importing a package under development.
        print(manifest.decode(), end="")
    elif (folder / "implementation.tsv").read_bytes() != manifest:
        raise ValueError("Adaptive Kinship sources disagree with implementation.tsv")
    return sha256(manifest).hexdigest()


IMPLEMENTATION = _implementation()
