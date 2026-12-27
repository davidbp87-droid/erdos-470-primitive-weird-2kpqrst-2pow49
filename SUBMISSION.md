# Submission — Erdős #470 finite partial (not complete, not prize-eligible)

Claim: complete census of primitive weird numbers of the form
n = 2^k·p·q·r·s·t (k ≥ 1, p < q < r < s < t odd primes; six distinct
prime factors, squarefree odd part, a subform of OEIS A258885)
for n ≤ 2^49 = 562,949,953,421,312: exactly 7 terms, listed with
factorisations and Δ(n) = σ(n) − 2n in data/terms_2pow49.txt:
44,257,207,676 (Δ=8), 5,832,805,095,788 (Δ=296),
71,533,833,896,404 (Δ=88), 125,258,675,788,784 (Δ=32),
147,578,947,676,144 (Δ=32), 154,978,413,004,756 (Δ=88),
284,033,761,640,668 (Δ=5704).
Erdős #470 (odd weird number, $10; infinitude of primitive weird
numbers) remains open; nothing here is prize-eligible.

Prior work declared: OEIS A258885 b-file has only 3 terms (two with
a squared odd prime, outside this form); its comments and
Amato–Hasler–Melfi–Parton arXiv:1803.00324 Table 2 give the three
known terms above (44,257,207,676; 125,258,675,788,784;
147,578,947,676,144), with no completeness claim; the other four
terms were not located in OEIS (value searches 2026-12-27: no
results) or in the literature checked — completeness to 2^49 is
claimed, not novelty of every term. OEIS A002975 b-file 1161 terms
to 1,590,817,681,408; A258884 b-file 24 terms, Links table 60 terms
to 494,478,950,216; sen-ltd/weird-numbers complete census below
2^36 (exactly one term of this form there, reproduced by our code).
Novelty checked 2026-12-27 before computing (OEIS entries incl.
b-files/Links/comments for A258885/A002975/A258884/A258883/A258882/
A258401/A273815, Zenodo/DataCite API, Erdős Problem a Day #470
submissions, teorth/erdosproblems issues, literature): Dec-2026
#470 work concerns the 2^k·p·q form and odd-weird bounds, not this
census. Negative search, no priority proof.

Verification: exact enumeration/classification in
code/census470_6.c (672,279,907 abundant candidates; greedy and
randomized-greedy semiperfect certificates; exact subset-sum test
for the remaining 7, all weird and primitive; shard log in
data/census_2pow49.log); independent Python verifier
code/verify_terms6.py (7/7 terms, negative controls rejected);
independent Python re-enumeration code/reenumerate6.py at 2^36
agreeing candidate-for-candidate (578,201) with the C census and
with the known single term below 2^36; ./run.sh PASS from a clean
copy; SHA256SUMS included.

Signed: David Balsa <davidbp87@gmail.com>
Consent to submit: yes.
AI disclosure: Muse (Meta) Spark 1.3 produced this work; David
authorised it and did not personally check it. No peer review.
