from mcp.server import MCPServer

INSTRUCTIONS = (
    "Tools for the NCI-60 cancer cell line panel as published by the NCI CellMiner database: compound activity "
    "across the 60 cell lines, molecular profiles of genes (transcript expression, RNA-seq, exome variants, copy "
    "number, methylation, protein), correlations between drug activity and molecular profiles, and NCI-ALMANAC "
    "drug combination scores. Correlations across 60 cell lines describe associations in this panel, not causes "
    "and not clinical response. Every result carries a `source` block with the CellMiner version and citations; "
    "quote it when you report numbers."
)

mcp: MCPServer = MCPServer(name="nci60-mcp", instructions=INSTRUCTIONS)
