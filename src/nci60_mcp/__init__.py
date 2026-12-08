from importlib.metadata import version

from nci60_mcp.main import run_app
from nci60_mcp.mcp import mcp

__version__ = version("nci60_mcp")

__all__ = [
    "mcp",
    "run_app",
    "__version__"
]


if __name__ == "__main__":
    run_app()
