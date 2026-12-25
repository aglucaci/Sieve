# Supplementary Table S1 — the screening registry

Every one of the 25 candidate datasets considered, of which 5 were fitted. Generated from `config/screening_candidates.yaml` by `scripts/make_screening_table.py`; the machine-readable form is `docs/screening_registry.csv`.

| # | Dataset | Country | Unit | Response states | Habitat axis | Panel | Status | Fitted | Deficiency |
|---|---|---|---|---|---|---|---|---|---|
| 1 | wuhan_shenzhen_megacities | China | library | three_state | urban gradient across Wuhan and Shenzhen | viral | suitable_after_repair | yes | recoverable (repair documented) |
| 2 | cambodia_rodent_interfaces | Cambodia | habitat_stratum | denominator | urban / semi-urban / rural trapping interfaces | viral | verified_suitable | yes | n/a (suitable) |
| 3 | he2022_game_animals | China | library | three_state | breeding farm / zoo / wild | viral | verified_suitable | yes | n/a (suitable) |
| 4 | madagascar_marojejy_landuse | Madagascar | animal | denominator | seven land-use types: village (including inside houses), flooded rice, agriculture, agroforestry, brushy regrowth, secondary forest, semi-intact forest inside Marojejy National Park | viral | verified_suitable | yes | n/a (suitable) |
| 5 | shandong_vector_surveillance | China | habitat_stratum | denominator | rural residential / urban residential / key industries / other (farmland, forestland) | mixed | verified_suitable | yes | n/a (suitable) |
| 6 | helsinki_brown_rats | Finland | habitat_stratum | denominator | — | mixed | blocked | no | recoverable (manual download) |
| 7 | rats_in_the_city_preprint | multiple | none | none | urbanisation gradient, per the abstract | none | blocked | no | recoverable (manual download) |
| 8 | berlin_urban_rats | Germany | library | positives_only | urban only | none | literature_only | no | structural (nothing to screen) |
| 9 | firth2014_nyc | United States | animal | denominator | — | non_viral | literature_only | no | structural (nothing to screen) |
| 10 | kane2024_yunnan | China | none | none | — | none | literature_only | no | structural (nothing to screen) |
| 11 | virion_clover | multiple | none | positives_only | — | none | literature_only | no | structural (nothing to screen) |
| 12 | hainan_rattus | China | none | none | — | none | no_artifact | no | recoverable (authors hold the table) |
| 13 | chile_protected_unprotected | Chile | animal | denominator | protected areas vs unprotected areas, both in natural landscapes | viral | reachable | no | unknown (not screened) |
| 14 | madagascar_thaiv | Madagascar | habitat_stratum | denominator | inside houses vs other peridomestic habitats | viral | reachable | no | unknown (not screened) |
| 15 | predict_eptp_consortium | multiple | animal | three_state | human-wildlife interface, assigned per surveillance site by the consortium | viral | reachable | no | unknown (not screened) |
| 16 | spain_rathev_national | Spain | animal | denominator | urban settings vs farms | viral | reachable | no | unknown (not screened) |
| 17 | spain_rathev_small_mammals | Spain | animal | denominator | urban areas, small ruminant farms and rural areas | viral | reachable | no | unknown (not screened) |
| 18 | urban_rat_review_2026 | multiple | study | denominator | none — every study is urban | viral | verified_suitable | no | n/a (suitable) |
| 19 | xin2025_guangdong | China | library | three_state | residential vs agricultural | mixed | verified_suitable | no | n/a (suitable) |
| 20 | btcn_virome | China | none | none | — | none | verified_unsuitable | no | structural |
| 21 | guangzhou_rodent_shrew | China | habitat_stratum | three_state | — | viral | verified_unsuitable | no | structural |
| 22 | kenya_kibera_taita | Kenya | habitat_stratum | denominator | Kibera informal settlement (urban) vs Taita Hills (rural) | viral | verified_unsuitable | no | structural |
| 23 | kenya_laikipia_landuse | Kenya | animal | denominator | paired cropland / pastoral / conserved sites, by design | non_viral | verified_unsuitable | no | structural |
| 24 | redfox_urban_rural | Australia | library | positives_only | urban vs rural land use, by design | viral | verified_unsuitable | no | structural |
| 25 | suburban_city_rodents | China | none | none | — | none | verified_unsuitable | no | structural |

## Why each candidate was or was not fitted

**1. wuhan_shenzhen_megacities** — Metatranscriptomics reveals urbanization-driven divergence in rodent viromes and zoonotic risks in Chinese megacities

- DOI: 10.1038/s42003-026-10711-0
- Sampling: 1,072 animals in 68 pooled libraries, median pool 17. Counted from the deposit.
- Arms present: urban — yes; wild/non-built — unknown
- Panel: viral, 35 lineages
- Depth: published_column
- Assessment: Fully retrieved and screened 2026-12-17, RAR included. What it has: 1,072 animals; per-animal Habitat_type with 8 levels including Urban_residential (511), Rural_residential (188), Field (24) and Shrub (2), so there is a genuine non-urban arm; two host species in both arms, satisfying the G5 overlap requirement that Kane et al. failed; per-library depth (Non-rRNA_reads, median 5.1M) and per-library pool size. OTUtable.xlsx IS a detection matrix: 56 pools x 35 viruses, 93.4% explicit zeros. But its 56 rows are exactly the 56 libraries that had at least one detection, and the 12 libraries with none are absent altogether. No row and no column is entirely zero. The row set is therefore selected …

**2. cambodia_rodent_interfaces** — Burden of rodent-borne viruses in rodents and zoonotic risk in humans in Cambodia

- DOI: 10.1128/spectrum.01394-25
- Sampling: 750 rodents across urban, semi-urban and rural interfaces over two seasons, giving 2,250 screenings and 78 positives across the three genera.
- Arms present: urban — yes; wild/non-built — no
- Panel: viral, 3 lineages
- Depth: not_applicable
- Assessment: Retrieved and read 2026-12-18, from the preprint; the published record at PMC12772294 could not be retrieved (Europe PMC returns HTTP 500 for both its full text and its supplementary files, the same failure seen for helsinki_brown_rats). The preprint's Table 1 gives, for each of three virus genera (Arenavirus, Hantavirus, HEV-C), positives with percentages against a stated rodent denominator, broken out by urban, semi-urban and rural interface across two seasons: 750 rodents in all. Negatives are arithmetic, so constraint 2 holds. Two limits. The grain is a habitat stratum, not a library, so these rows cannot be stacked in the library-level likelihood. And the assay is targeted (three …

**3. he2022_game_animals** — Virome characterization of game animals in China reveals a spectrum of emerging pathogens

- DOI: 10.1016/j.cell.2022.02.014
- Sampling: 1,941 animals in 239 pooled libraries; 18 species in five mammalian orders. Counted from Table S1, whose Order column holds six values, one of which (Laurasiatheria) is a superorder rather than an order; the paper's "five" is correct.
- Arms present: urban — no; wild/non-built — yes
- Panel: viral, 102 lineages
- Depth: sra_runinfo
- Assessment: Retrieved and screened 2026-12-18. No longer blocked: PMC's download endpoint still serves a reCAPTCHA, but Cell is an Elsevier title, and the Elsevier CDN serves both supplementary spreadsheets without any challenge once the PII is known. The PII came from Crossref. This is the same route that retrieved guangzhou_rodent_shrew; nothing was worked around. Only mmc1 and mmc2 exist as .xlsx; mmc3 and up are 404. The second library-grain dataset in the registry, and the larger one. Table S2 is 102 viral species x 239 libraries of RPM, 99.10% zeros. Table S1 gives all 239 libraries with species, order, province, sample type, collection date, pool size and `Living condition`. The two tables agree …

**4. madagascar_marojejy_landuse** — Effect of Land-Use on Hantavirus Infection Among Introduced and Endemic Small Mammals of Madagascar

- DOI: 10.1002/ece3.70914
- Sampling: 1,681 terrestrial small mammals trapped and 1,663 tested, plus 350 bats of which 227 were tested, over five years; 794 of the tested animals were Rattus rattus. From the Results section of the open-access full text.
- Arms present: urban — yes; wild/non-built — yes
- Panel: viral, 1 lineages
- Depth: not_applicable
- Assessment: The most interesting candidate the search has produced, and it bears directly on a claim this paper makes. It is the first candidate in this registry that holds BOTH POLES of the stated estimand. Traps were set inside village houses and inside semi-intact forest in a national park, with five land-use types in between. Every other deposit here holds one pole and something near the other, which is the gap the paper is built on. The response is three-state, and printed by the authors rather than inferred: 1,681 animals were trapped and 1,663 tested, so 18 are never-tested rather than negative; 350 bats were caught and 227 tested. Tested-and-absent is explicit and emphatic -- every endemic …

**5. shandong_vector_surveillance** — Rodent Ecology and Etiological Investigation in China: Results from Vector Biology Surveillance — Shandong Province, China, 2012-2022

- DOI: 10.46234/ccdcw2024.193
- Sampling: 4,145 rodents from 593,563 trap-nights, 2012-2022; pathogen testing covers the 2020-2022 captures only. Table 1 carries 2,749 screenings in the arms that were fitted.
- Arms present: urban — yes; wild/non-built — yes
- Panel: mixed, 2 lineages
- Depth: not_applicable
- Assessment: Not yet screened. The abstract, read 2026-12-18, states 4,145 rodents over 593,563 trap-nights, with capture rates by habitat and positive detection rates for Hantavirus 2.58%, Leptospira interrogans 1.10%, Rickettsia typhi 0.94%, Anaplasma phagocytophilum 0.16% and Francisella tularensis 0.19%. The habitat vocabulary is the closest match in the whole registry to Sieve's own five categories, and both arms are present. Two unresolved questions decide whether it is usable, and both need Table 1 in front of you: whether the positive rates are broken out by habitat or only pooled across the province, and whether the denominator per habitat is stated. Note before spending time on it that only …

**6. helsinki_brown_rats** — Zoonotic pathogens and parasites in urban brown rats, Helsinki 2018-2023

- DOI: 10.2807/1560-7917.es.2024.29.40.2400031
- Sampling: 288 rats against a multi-pathogen panel. From the abstract; not retrieved.
- Arms present: urban — yes; wild/non-built — no
- Panel: mixed, 2 lineages
- Depth: not_applicable
- Assessment: 288 rats screened against a multi-pathogen panel with stated denominators, so the negatives are real. Urban only, and the panel is mostly bacteria and parasites rather than viral lineages, which is the same shape as Firth et al. 2014. Worth screening for the denominators alone; not a comparison arm. Not retrieved 2026-12-17. eurosurveillance.org answers with a Cloudflare interstitial (HTTP 403, "Just a moment..."), Europe PMC's full text returns 504 then 500, and PMC serves its viewer page rather than the record. The journal is fully open access, so this is bot handling and not a licence question: open the article in a browser and save the tables, then `sieve screen` them. Challenges are …

**7. rats_in_the_city_preprint** — Rats in the city: implications for zoonotic disease risk in an urbanizing world

- DOI: 10.1101/2021.03.18.436089
- Arms present: urban — yes; wild/non-built — unknown
- Panel: none
- Depth: none
- Assessment: Not retrieved 2026-12-18. bioRxiv answers the full-text URL with HTTP 403; challenges and refusals are never worked around. Europe PMC has the record but isOpenAccess = N, inPMC = N, hasPDF = N, hasSuppl = N, and no PMCID, so there is no full text to fetch there either. A search for a published journal version found none, five years after posting. Worth one look if it is ever published, on the strength of the abstract alone: rodent-microbe bipartite networks along an urbanisation gradient implies a host x taxon matrix, which is the right shape. Note that C. Firth is an author on firth2014_nyc, whose panel was bacterial and protozoan; this may be the same kind of assay rather than a virome. …

**8. berlin_urban_rats** — Metagenomic identification of novel enteric viruses in urban wild rats and genome characterization of a group A rotavirus

- DOI: 10.1099/vir.0.070029-0
- Arms present: urban — yes; wild/non-built — no
- Panel: none
- Depth: none
- Assessment: 20 wild Norway rats from Berlin, intestinal contents, viral metagenomics. Urban only, so there is no comparison arm, and the reported output is a description of which virus families were found rather than a library x lineage matrix. Not open access, so nothing was retrieved. Listed to record that the European urban rat literature was searched and what it holds, not as a candidate to chase.

**9. firth2014_nyc** — Firth et al. 2014, New York City Rattus norvegicus

- DOI: 10.1128/mBio.01933-14
- Arms present: urban — yes; wild/non-built — no
- Panel: non_viral, 0 lineages
- Depth: none
- Assessment: Urban only, so there is no contrast arm. Its Table S1 is a PCR screening panel for 18 bacterial and 2 protozoan pathogens — a genuine tested-and-absent record, but for bacteria rather than viral lineages, and from a single habitat.

**10. kane2024_yunnan** — Kane et al. 2024, Yunnan small mammals

- Arms present: urban — yes; wild/non-built — yes
- Panel: none, 0 lineages
- Depth: none
- Assessment: Two habitats, but no host species observed in both, which fails the overlap requirement enforced by QC gate G5. The paired estimand is not estimable without species present on both sides.

**11. virion_clover** — VIRION / CLOVER host-virus association databases

- Arms present: urban — no; wild/non-built — no
- Panel: none
- Depth: none
- Assessment: Positives-only by schema: an association is recorded when observed and absent otherwise. Confirmed from the schema, not inferred. Useful for host-range priors, never for negatives.

**12. hainan_rattus** — Rattus norvegicus and R. tanezumi as hub hosts on Hainan Island

- Arms present: urban — unknown; wild/non-built — yes
- Panel: none, 0 lineages
- Depth: none
- Assessment: Reads deposited at the National Microbiology Data Center, which Sieve has no handler for. No processed detection table located.

**13. chile_protected_unprotected** — Hantavirus infections and small mammal diversity in Chile: No differences between protected and unprotected areas highlight the need for public health strategies

- DOI: 10.1371/journal.pntd.0013668
- Sampling: 627 small mammals across 22 sites (11 protected, 11 unprotected) and 12,898 trap-nights. From the abstract.
- Arms present: urban — no; wild/non-built — yes
- Panel: viral, 1 lineages
- Depth: not_applicable
- Assessment: A well-powered null with a real denominator -- ANDV seroprevalence identical at 9.5% in protected and unprotected areas -- and the wrong contrast for this project. Both arms are natural landscapes. The axis is protection status, a conservation treatment, not the built-to-unbuilt axis the estimand is defined on, so `habitat_arms` records one arm rather than two: there is no settlement pole for a species to appear in. That is why it is recorded here rather than pursued, and it is worth recording, because a reader could easily mistake "protected vs unprotected" for an urbanisation contrast. One viral lineage besides.

**14. madagascar_thaiv** — Geographical distribution and relative risk of Anjozorobe virus (Thailand orthohantavirus) infection in black rats in Madagascar

- DOI: 10.1186/s12985-018-0992-9
- Sampling: 1,022 rodents: 897 Rattus rattus and 125 Mus musculus. From the abstract; not retrieved.
- Arms present: urban — yes; wild/non-built — no
- Panel: viral, 1 lineages
- Depth: not_applicable
- Assessment: Not yet retrieved. Reported prevalences are 111/897 Rattus rattus and 2/125 Mus musculus, which is a denominator table with two host species and so could in principle pass the overlap gate. Against it: one viral lineage only, and the habitat variable is inside-house versus other peridomestic habitat, which is a within-settlement contrast rather than the settlement-versus-wild axis the project declares. Lowest priority of the three; listed so the next survey does not re-find it.

**15. predict_eptp_consortium** — PREDICT Emerging Pandemic Threats Project - Consensus PCR Test Results

- DOI: 10.5281/zenodo.19476381
- Sampling: Roughly 826,000 individual PCR tests across 30+ countries, 2009-2019, estimated from the compressed row density of the mirrored test table; a 28,031-row sample from three countries alone holds 4,143 specimens and 62 host species.
- Arms present: urban — yes; wild/non-built — yes
- Panel: viral, 10 lineages
- Depth: not_applicable
- Assessment: Identified 2026-12-25 as the candidate positive control for the information-loss validation, and it is the only candidate in this registry that carries the three-state response EXPLICITLY rather than by inference. Each row of the test table is one specimen x one viral family, with TestResult in {Positive, Negative, Testing not completed} -- so tested-and-absent and never-assessed are distinct values in the source, not reconstructed by us. Ten viral families are assayed by consensus PCR, a median of five to six per specimen. In the three-country sample 30 of 62 host species appear at more than one site, so the host-overlap requirement of G5 is reachable rather than hopeful. …

**16. spain_rathev_national** — National survey of the rat hepatitis E virus in rodents in Spain, 2022 to 2023

- DOI: 10.2807/1560-7917.es.2025.30.12.2400473
- Sampling: 481 rats analysed, 125 positive (26.0%, 95% CI 22.3-30.1). From the abstract.
- Arms present: urban — yes; wild/non-built — no
- Panel: viral, 1 lineages
- Depth: not_applicable
- Assessment: Two arms with a denominator behind each, at animal grain: ratHEV in urban settings (25.6%) against farms (29.8%), over 481 rats of two Rattus species. The contrast is settlement against agricultural -- He's estimand, not the settlement-against-wild one the paper poses -- and there is no unbuilt arm. One viral lineage, by targeted RT-qPCR. Both Rattus species appear to span the two settings, so overlap is plausible, but the per-setting denominators and the species-by-setting breakdown are not in the abstract and the tables are not retrieved.

**17. spain_rathev_small_mammals** — Occurrence and genetic diversity of the zoonotic rat hepatitis E virus in small mammal species, Spain

- DOI: 10.1186/s13567-025-01492-1
- Sampling: 514 animals of seven small mammal species, 15 positive (2.9%, 95% CI 1.8-4.8). From the abstract.
- Arms present: urban — yes; wild/non-built — no
- Panel: viral, 1 lineages
- Depth: not_applicable
- Assessment: The abstract carries a three-state response in miniature: of seven species screened, three were positive with explicit denominators (house mice 11/76, common voles 2/288, garden dormice 2/8) and the remaining four were screened and negative. Absence is reported, not omitted. One viral lineage. Three habitat labels are named -- urban, small ruminant farms, rural -- but "rural" in a Spanish farmland context is unlikely to be an unbuilt arm, and the abstract does not give counts per habitat. The same open question as the Madagascar candidate: the per-habitat cells decide it and they are not retrieved.

**18. urban_rat_review_2026** — Viral pathogens in urban rats: a One Health systematic review

- DOI: 10.1016/j.onehlt.2026.101468
- Sampling: 70 studies, tabulated as 145 country-study-virus rows; 40 of those report zero positives out of a stated denominator. Counted from the six in-body tables.
- Arms present: urban — yes; wild/non-built — no
- Panel: viral, 29 lineages
- Depth: not_applicable
- Assessment: Retrieved and tabulated 2026-12-17. 70 studies across Europe, Asia, the Americas and the Caribbean. Its six tables give, per country-study-virus, BOTH the positives and the number of rats tested. The row count was corrected on 2026-12-22, when the tables were parsed rather than counted: the six tables hold 145 body rows, but ten of those are the review's own "In total (country)" subtotals, which are sums of the rows above them. The genuine study rows are 135, of which 39 (29%) report zero positives out of a stated denominator. Counting the subtotals, as the earlier note did at 145 and 40, enters ten countries twice and inflates every denominator. That is a genuine tested-and-absent record …

**19. xin2025_guangdong** — Infectome of small mammals in Guangdong

- DOI: 10.1038/s41467-025-66462-9
- Sampling: 858 animals; 2,408 libraries, of which 1,168 are in the published matrix. Counted from Supplementary Tables 2 and 4.
- Arms present: urban — yes; wild/non-built — no
- Panel: mixed, 42 lineages
- Depth: published_column
- Assessment: Not the primary dataset, despite being by far the largest. It was the primary dataset until 2026-12-17, when measuring it showed that no published file carries a per-animal or per-library habitat label: the design puts both arms at the SAME localities, 693 animals sit on 81 distinct coordinate pairs with up to 48 on one, and only Table 1's aggregate counts separate the arms. Habitat is therefore unrecoverable by spatial join. All 185,416 of its cells harmonize cleanly and all of them drop at the `known_habitat` step. The labels certainly exist upstream, since the authors analysed habitat as a variable; one email to the corresponding author would unlock 1,168 unpooled libraries. Note also …

**20. btcn_virome** — BtCN-Virome (Yan et al. 2025)

- DOI: 10.6084/m9.figshare.24515056
- Arms present: urban — no; wild/non-built — yes
- Panel: none, 0 lineages
- Depth: none
- Assessment: Retrieved and screened 2026-12-17. The ecological deposit is three pool-level covariate tables with one aggregate viral count; no detection cells at any granularity. Serves as the scan's negative control.

**21. guangzhou_rodent_shrew** — Rodent- and shrew-borne viral diversity in Guangzhou

- DOI: 10.1016/j.virs.2025.12.009
- Sampling: 17 location x species groups in Table S2. Counted from mmc3.
- Arms present: urban — yes; wild/non-built — no
- Panel: viral, 12 lineages
- Depth: published_column
- Assessment: Retrieved and screened 2026-12-17. All 13 supplementary tables fetched; 11 are amino-acid identity matrices, accession lists or primer tables. Table S2 is the only one with cells: 17 rows x 12 viral FAMILIES of mapped read counts, 66.7% explicit zeros, with a Total reads column for depth. It also carries an urbanisation axis — "Main urban" against the Zengcheng, Panyu and other districts — which is more than most candidates offer. It is still unusable for the primary estimand, for a reason that is about grain rather than missing zeros: a row is a location x species GROUP, not a library. There are 17 of them, the columns are families rather than lineages, and the pooling is undocumented, so …

**22. kenya_kibera_taita** — Rat hepatitis E virus and novel paramyxoviruses in synanthropic rodents and shrews in Kenya

- DOI: 10.1016/j.onehlt.2026.101625
- Sampling: 228 rodents and shrews: 195 from Kibera (urban) and 33 from Taita Hills (rural). Counted from Table 1.
- Arms present: urban — yes; wild/non-built — no
- Panel: viral, 2 lineages
- Depth: not_applicable
- Assessment: The design is right and the response is right. Two sites, one urban and one rural, 228 animals screened by PCR against six viral families, and Table 1 gives positives over an explicit denominator per species per virus — 0/42, 3/5, 1/148. Negatives are real by construction. It fails on the overlap gate, completely. NO species occurs at both sites. Kibera yields Rattus rattus (42), Mus musculus (148) and Rattus norvegicus (5); Taita Hills yields Mastomys natalensis, Praomys delectorum, Mus minutoides, Acomys ignitus, Cricetomys and two Crocidura. The urban and rural rodent communities are disjoint, so habitat is perfectly confounded with species and no paired contrast exists at any grain. …

**23. kenya_laikipia_landuse** — Interacting effects of land use and climate on rodent-borne pathogens in central Kenya

- DOI: 10.1098/rstb.2016.0116
- Sampling: 884 small mammals screened by PCR against eight pathogen genera across paired cropland, pastoral and conserved sites. Read from the Results.
- Arms present: urban — no; wild/non-built — yes
- Panel: non_viral, 0 lineages
- Depth: not_applicable
- Assessment: The strongest design in the registry on every axis except the one that matters most, and it is kept for that contrast. What it has: 884 individually screened animals — ANIMAL grain, not a habitat stratum — against a fixed eight-genus PCR panel, so negatives are real by construction and two of the eight (Rickettsia, Babesia) returned zero positives across the whole study, which is a tested-and-absent record in the strictest sense. Paired sites by experimental design, with a replicated wildlife-exclosure manipulation. What rules it out: not one of the eight genera is a virus. Anaplasma, Babesia, Hepatozoon, Theileria, Bartonella, Borrelia, Coxiella and Rickettsia are bacteria and apicomplexan …

**24. redfox_urban_rural** — Red fox viromes in urban and rural landscapes

- DOI: 10.1093/ve/veaa065
- Sampling: 10 pooled libraries (liver and faeces) from urban and rural foxes. Counted from Table 1.
- Arms present: urban — yes; wild/non-built — yes
- Panel: viral, 20 lineages
- Depth: none
- Assessment: The most instructive near-miss in the registry, and worth keeping for that reason. The design is exactly right: foxes sampled across an urban-rural gradient, one host species in both arms, so G5 would pass on a single species. Table 1 even gives ten libraries with land use, sample type, pool size and a yes/no for whether viral transcripts were found. It fails on the response. Table 2 is positives-only: one row per virus discovered, carrying land use, contig length, relative abundance and closest GenBank match. A virus absent from a library is simply not a row, so for any given lineage there is no way to tell a library that was negative from one that was never compared against it. Table 1's …

**25. suburban_city_rodents** — Virome characterization of field-collected rodents in a suburban city

- DOI: 10.1038/s41522-025-00740-8
- Arms present: urban — yes; wild/non-built — unknown
- Panel: none, 0 lineages
- Depth: none
- Assessment: Retrieved and screened 2026-12-17. The supplement is seven sheets and every one is annotation: sample lists, assembly statistics, virus inventories and accession tables. No library x lineage grid at any granularity, so there is nothing to read a negative from. The reads are deposited, so a detection matrix could be built from scratch, but that is a read-mapping study rather than a reuse of published screening.

