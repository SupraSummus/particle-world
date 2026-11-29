# Agent Development Guide

Entry point for AI agents working on this codebase.
[README.md](README.md) is the experiment: its model, what was found, what is to do,
and how to check a change ("Working on it").
Each file's header comment says what is in it.

## Rules

0. **Simplicity first.** Make it so simple that there are obviously no deficiencies.
   Judge every change by it, and prefer deleting to adding.
1. **No dangling files.** Every file is imported, referenced by config,
   or linked from here or README.md.
2. **Minimal docs.** Prefer code comments for implementation details.
   Delete outdated docs rather than letting them mislead.
   When changing code, grep README.md for mentions and update them.
3. **Follow existing patterns** in neighbouring files.
4. **Semantic line breaks in Markdown** ([sembr.org](https://sembr.org/)).
   One sentence per line, and break after a clause where it helps.
   Keep lines under about 80 characters, except for links and code.
