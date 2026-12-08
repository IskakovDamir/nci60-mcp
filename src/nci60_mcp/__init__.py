from importlib.metadata import version

from nci60_mcp.main import run_app
from nci60_mcp.mcp import mcp

__version__ = version("nci60-mcp")

__all__ = ["mcp", "run_app", "__version__"]
