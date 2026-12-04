import os
import tempfile

# The server reads its settings at import: point its run workspace at a temporary directory.
os.environ.setdefault("NICEOPS_MCP_RUNS", tempfile.mkdtemp(prefix="niceops_mcp_test_"))
