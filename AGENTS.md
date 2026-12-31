# Files and closed routes

Rules for anyone, person or model, who adds or edits files here.

1. One statement in one place. Before opening a file, look for the one that
   owns the result (`README.md`, `models/README.md`, `NEXT.md`). If the new
   text replaces a statement, edit the old one in the same commit. If it only
   uses it, link it and do not repeat the proof.
2. The Markdown file is the source. The PDF is built from it with the
   `Makefile`; a new note needs its rule there. Do not commit the generated
   `.tex`. Draw figures in a file of their own and commit the image.
3. A sampling plan registered before the data stays, unchanged, next to the
   report. An intermediate report is removed once the final one holds its
   numbers and nothing frozen links to it.
4. When a new measurement moves a number quoted in `README.md` or `NEXT.md`,
   update both in the same commit.
5. A closed route takes one or two sentences where it was tried: the route,
   the calculation that closes it with its scope, its escapes, and the commit
   and lines of the calculation. It gets no file, section or table of its own.
   A bound or no-go that a surviving result uses stays with that result.
6. A closed route needs a calculation. "Not found" and "not derived" are not
   closed routes. Delete the sentence when its hypothesis fails.
7. Eliminating a candidate is support and no progress on an open question. Do
   not open a ticket or a calculation whose goal is to rule something out,
   unless the owner asks for that test or it was registered beforehand.
8. Files listed in `releases/*/SHA256SUMS` are verified at their tag. They may
   change on the default branch; never edit the release folder.
9. If a deleted file holds one line worth keeping, save it in an issue and
   cite the issue in the commit message; if the line is dropped, quote it
   there. When in doubt, keep the file.
