# Citation verification protocol

Language models fabricate references and attribute statements that sources do not make. Every reference in the manuscript must come from a retrieved source or from the user's own library, and must have an entry in the verification log.

## Rules

- Never write a reference from model memory, not even a well-known one. Retrieve it first.
- Never fill a missing field (year, volume, pages, DOI) by guessing. Leave it as PENDING.
- A reference supports a sentence only if someone has read at least the abstract and the relevant passage of the source.
- Publisher policies require authors to verify references themselves. The log is what the user uses to do that.

## Steps

1. **Retrieve.** Search for the work with the available tool (web search, a scholarly search API, a connected reference manager) or take it from the user's BibTeX, DOIs or PDFs. If no tool and no user material is available, mark the reference as pending.
2. **Resolve.** Resolve the DOI or the publisher page. Compare title, authors, year, venue, volume and pages with the retrieved record. Any mismatch is recorded, never silently corrected from memory.
3. **Support.** Extract the passage that supports the sentence in the manuscript (short, in quotation marks, with page or section). If the source does not support the sentence, change the sentence or drop the citation.
4. **Log.** Write one row per reference in the verification log.
5. **Format.** Only after logging, format the reference in the venue's style.

## Verification log

Keep it as `citation-log.csv` next to the manuscript.

| Column | Content |
| --- | --- |
| `key` | Citation key used in the manuscript. |
| `doi_or_url` | Resolved DOI or stable URL. |
| `title`, `authors`, `year`, `venue` | As read in the retrieved record. |
| `retrieved_via` | Search tool, API, user library or user PDF. |
| `metadata_match` | yes, or the fields that differ. |
| `supporting_passage` | Short quotation with page or section. |
| `manuscript_sentence` | The sentence it supports, with its section. |
| `status` | verified, mismatch, pending or rejected. |
| `checked_on` | Date of the check. |

## Mechanical checks (cheap worker)

- Every citation key in the manuscript exists in the log with status verified.
- Every verified entry is cited at least once.
- DOIs resolve.
- No duplicate entries with different keys.
- Report only the list of findings; do not fix entries.
