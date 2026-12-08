from fastmcp import FastMCP

mcp: FastMCP = FastMCP(
    name="nci60-mcp",
    instructions="MCP server for NCI-60 drug activity, molecular profiles and drug-gene correlations from the NCI CellMiner database",
    on_duplicate_tools="error",
)
