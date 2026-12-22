# Break-site glossary: CBMs, break sites and retention boundaries

**Status:** working vocabulary for the PDE manuscripts (*O. tipulae* CBM repertoire, #98; variable elimination, #99). Refine here, not in the drafts.

## Four distinctions

1. **Continuants vs occurrents** (BFO). A sequence persists; breakage happens. "CBM" names a sequence; "break site" names a place by an event.
2. **Dispositions.** A CBM is a sequence disposed to be broken, as salt is soluble before it meets water. A break site is where that disposition is observed to be realised.
3. **Roles.** A role is borne because of context. "Retention boundary" is a role: a break site holds it when it separates DNA eliminated from the soma from DNA retained there. A terminal GRS has one retention boundary, an intercalary GRS two, one per flank; a break site with retained DNA on both sides is a fission site. The same site can hold different roles in different isolates.
4. **Instruments vs kinds.** The motif model is an operational definition (Bridgman), validated by agreement with an independent method (Hacking's argument from coincidence). It detects the kind; it is not the kind.

**Orientation.** Direction is given by side, not by chromosome position: each break site has an *eliminated side* and a *retained side*. "Inward", "outward" and "outer" are shorthand for these at chromosome ends only.

## Glossary

| Term | Category | Definition | Licensing evidence |
|---|---|---|---|
| CBM | kind (sequence type) | class of sequences broken during elimination | breakage at members; family resemblance kept by copying |
| CBM copy / allele | instance (sequence token) | one physical CBM at one position in one genome | sequence (assembly, reads) |
| CBM family | lineage | CBM copies related by descent (e.g. FAM01–12 in *O. tipulae*) | CBM and flank identity |
| motif model / score | instrument | PWM and its scores; detects CBMs in a given genome | agreement with END-seq break sites |
| break site | event-defined position | position where DNA breaks during elimination | END-seq dual-strand peaks; precise telomere addition |
| retention boundary | role | break site separating eliminated from retained DNA; at a chromosome end, the innermost break site | healed reads on its retained side; END-seq |
| outer site | role | break site within eliminated DNA (on the eliminated side of a retention boundary) | END-seq; masked in WGS by elimination |
| fission site | role | break site with retained DNA on both sides; splits a chromosome without eliminating DNA | healed reads on both sides; END-seq |
| somatic end | outcome | a telomere-healed retained side of a break site (retention boundary or fission site); the only known outcome of breakage in nematodes | healed reads, long reads |
| GRS | region (defined by retention boundaries) | DNA eliminated from the soma: terminal (between a retention boundary and the telomere) or intercalary (between two retention boundaries, whose removal leaves two somatic ends) | depth, assemblies |
| canonical (Dockendorff et al. 2022) | others' term | the CEW1 retention boundaries | — |
| SFE (Dockendorff et al. 2022) | others' term | used for the sequence at the 12 CEW1 boundaries, for the hits of a motif model at FIMO *P* < 10⁻⁴ (>10,000 in CEW1) and for 399 telomere-junction positions in wild isolates, most carrying no CBM; not a single class. Shares the 12 boundary sequences with the CBM; the functional SFE consensus (Srinivasan et al. 2026) is a CBM | — |

## Rules

1. Claims about the kind need instances: "CBMs are copied, not created" rests on the histories of individual copies.
2. Claims about the instrument stay with it: "every site scores ≥ X" is a fact about the model; "recognition requires Y" is not.
3. "Break site" requires breakage evidence for that genome or state. In *O. tipulae* CEW1, END-seq covers all 25 CBMs; for copies in other isolates, breakage is inferred from identity unless the copy is the retention boundary and healing shows it.
4. Roles shift; CBMs stay. Losing a retention boundary makes the next break site on its eliminated side the new boundary (nothing "switches"), so the GRS shrinks from that flank, terminal or intercalary. If no break site remains on that flank, the flank is not broken: no CBM, no fission (a single CBM inserted inside a chromosome yields a fission; Srinivasan et al. 2026), so an intercalary segment stays joined to that flank and is retained. A copy on the eliminated side of a boundary leaves the somatic end unchanged.
5. Read counts measure detectability, not breakage. Healing at outer sites lies on DNA being eliminated, so WGS undercounts it.
6. Use "break site" and "breakage" as nouns and "is cut" (passive) as the verb; avoid "break" as a verb, "healing position", and "GRS" in running prose (use "eliminated DNA" outside Methods).

## Central relation (*O. tipulae*)

In CEW1, CBMs and break sites coincide: two independent readings (END-seq, sequence model) pick out the same 25 positions. Across isolates, every retention boundary placed lies at a CBM copy, and boundaries change only by losing a site or by gaining a copy that becomes innermost.

Named edge cases: a somatic end with possibly no break site (JU1094 III-L, if its telomere is germline); a CBM altered in sequence that keeps its disposition and its role as retention boundary (IV-L.1 clade allele); a retention boundary whose CBM is half assembled (DF5110 V-L).
