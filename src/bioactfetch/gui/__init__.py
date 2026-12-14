"""The browser interface, which calls the same library code as the CLI.

Author: Saba Iftkhar. Created 2026-12-13.

Streamlit was chosen over a desktop toolkit for one reason: install cost. A
person who clones the repository runs `pip install -e ".[gui]"` and
`bioactfetch gui`, and the page opens in the browser they already have. Qt or
wxPython would mean a platform-specific toolkit, and a web framework would mean
writing a front end. The same layout runs on a laptop and on a server behind a
port, which is what a shared group tool needs.

No analysis logic lives here. Every panel calls the same function the CLI calls,
so a result obtained in the browser can be reproduced by a command, and the
command is what goes in a methods section.
"""
