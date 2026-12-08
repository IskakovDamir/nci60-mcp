from mcp.client import Client

import nci60_mcp


def test_package_has_version():
    assert nci60_mcp.__version__ is not None


async def test_mcp_server():
    async with Client(nci60_mcp.mcp) as client:
        result = await client.call_tool("greet", {"name": "test"})
        assert result.structured_content == {"result": "Hello, test!"}
