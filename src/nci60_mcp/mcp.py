from importlib.metadata import version
from typing import Any

from mcp.server import MCPServer
from mcp.server.context import CallNext, HandlerResult, ServerRequestContext
from mcp_types import CallToolResult, TextContent, ToolAnnotations

INSTRUCTIONS = (
    "Tools for the NCI-60 cancer cell line panel as published by the NCI CellMiner database: compound activity "
    "across the 60 cell lines, molecular profiles of genes (transcript expression, RNA-seq, exome variants, copy "
    "number, methylation, protein), correlations between drug activity and molecular profiles, and NCI-ALMANAC "
    "drug combination scores. Correlations across 60 cell lines describe associations within this panel. They say "
    "nothing by themselves about cause or about response in patients. Every answer that is not an error message "
    "carries a `source` block with the CellMiner version and citations; quote it when you report numbers."
)
# Hints for MCP clients. The tools change nothing except this server's own cache of CellMiner files. A tool that
# needs a data set which is missing from the cache starts its download from CellMiner, hence the open-world hint.
READS_CELLMINER = ToolAnnotations(read_only_hint=True, open_world_hint=True)
READS_LOCAL_CACHE = ToolAnnotations(read_only_hint=True, open_world_hint=False)


async def check_argument_names(ctx: ServerRequestContext[Any, Any], call_next: CallNext) -> HandlerResult:
    """Answer a tool call that misnames or omits an argument with a message that lists the tool's arguments.

    The MCP SDK drops arguments a tool does not have, so a misspelt name (``data_set`` for ``dataset``) would run
    the tool with the default value and return an answer to a question that was not asked. A tool without
    arguments has no default to fall back on, and some clients send a placeholder argument to such a tool, so
    unknown names are let through there.
    """
    if ctx.method == "tools/call" and ctx.params:
        given = ctx.params.get("arguments") or {}
        for tool in await mcp.list_tools():
            if tool.name != ctx.params.get("name"):
                continue
            known = list(tool.input_schema.get("properties", {}))
            unknown = [name for name in given if name not in known] if known else []
            absent = [name for name in tool.input_schema.get("required", []) if name not in given]
            if unknown:
                problem = f"{tool.name} has no argument {', '.join(repr(name) for name in unknown)}."
            elif absent:
                problem = f"{tool.name} needs the argument {', '.join(repr(name) for name in absent)}."
            else:
                break
            listing = f"Its arguments are: {', '.join(known)}."
            return CallToolResult(content=[TextContent(type="text", text=f"{problem} {listing}")], is_error=True)
    return await call_next(ctx)


mcp: MCPServer = MCPServer(
    name="nci60-mcp",
    version=version("nci60-mcp"),
    instructions=INSTRUCTIONS,
    middleware=[check_argument_names],
)
