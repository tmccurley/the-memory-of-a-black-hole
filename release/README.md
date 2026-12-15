# Public release and authorship review

The package is a private review copy. The latest three manuscripts take precedence over the 38-page historical synthesis. The Git working copy is intended for private review. No public deposition, journal submission, project DOI or blanket license is recorded here. The [original six checks](../static_shell/Paper1_Author_Review_v3.md) remain open. The assistant can execute a calculation and check it another way. Only a person who performed the review can certify their own work.

## What the author should record

Use [the review log](review.csv) for actual names, dates, source version, command or derivation, observed output, differences and disposition. The log is a working form, not part of the article. It begins with every human entry open. A human check of an AI-assisted result does not alter how it was produced. Preserve the original tool use in the disclosure even after completion. Report the specific work the author verified, including material limitations. The original project record identifies ChatGPT (Codex) and feedback from Google Gemini. Exact version identifiers for all historical sessions are not documented here. Recover available session details from the original records. Do not guess or assign the current version to past work.

## Disclosure for a prospective submission

The manuscripts now identify the research director separately from the AI contributions. Each describes computational checks as internal. Before submission the author needs to read and verify the manuscript, correct it where necessary, decide whether the work meets the venue's authorship and supervision standards, and take responsibility for it. Review current venue policies again when preparing submission files.

* [AAS journals, including ApJ and AJ](https://journals.aas.org/author-llm-guidelines). Disclose which tools were used and for what. Human supervision and review of scientific writing and visualization matter. Disclosure alone does not cure unsupervised generation. Review the actual wording, figures and source attribution. Check the journal submission form in addition to the manuscript.
* [MNRAS, section 3.2](https://academic.oup.com/mnras/pages/General_Instructions). Include the disclosure in the cover letter as well as in the methods or acknowledgments. A possible statement for the letter to accompany the static paper follows below.
* [APS, including Physical Review D](https://journals.aps.org/authors/appropriate-use-ai-tools). Explain research use in the methods and disclose substantive assistance in preparing the manuscript. Supply the actual tools and versions, the role of each, and the author's supervision and verification. The current AASTeX research copy has a methods sentence and disclosure. A journal submission would need the applicable format, recorded versions, and the human verification account. See also [APS style](https://journals.aps.org/authors/style-basics).

### MNRAS cover-letter disclosure for author completion

> I directed the research. I used OpenAI ChatGPT (Codex) for assistance with mathematical derivations, code development and execution, analysis of archival measurements, internal checks, interpretation and manuscript drafting. Python scripts generated the figures from the data and numerical calculations. I also considered revision suggestions from Google Gemini. The manuscript describes these contributions and the limits of the computational checks.

Before using this wording, verify each assertion against the actual project history and add the work the author personally performed. The wording makes no claim that a journal has approved this process.

## Archive identity

The proposed deposit is one versioned research collection. Each article identifies its own top-level folder. The shared JWST table is deliberately duplicated for independent use and checked for byte identity. The MAST DOI in the articles identifies telescope data. Do not reuse that DOI as the study identifier.

1. Confirm the contact details on the title pages and the accuracy of the credits. Decide which historical records to distribute. Review data permissions, software licenses, correspondence, metadata and any duplicate copies of third-party material. Keep private records out of the public commit. Do not attach a blanket license to third-party products.
2. Create the release on the researcher's chosen account only after approval. Link the version associated with this set of results. If using a single deposit, verify its title, creator, version and file checksums. For separated deposits cite the corresponding record with each article. Store the source URL and archived version metadata in the release log.
3. Each paper reads a small record.tex in its paper directory. In a new working copy replace the author-contact sentence with the exact verified repository citation and version DOI. The file belongs to the project record. Do not edit the MAST link or reuse a DOI of a different version. Add the full data/software citation in the bibliography where the venue requires it.
4. Rebuild all affected articles, recheck the release against the cited record, regenerate manifests in the working copy and attach the final checksums to the release notes. Keep archived identifiers immutable. The current package contains no automatic upload action. A new public version may need different files from the private research copy.
