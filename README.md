# Erdős #683: exhaustive check of P(C(n,k)) >= min(n-k+1, k^{1.4649}) for all n < 10^10 (computational only)

Status claimed: PARTIAL, (d) computational-only. Nothing here proves the conjecture; it is a checked finite regime.

## Statement
P(n,k) = largest prime factor of C(n,k). Problem #683 asks for c>0 with P(n,k) >= min(n-k+1, k^(1+c)) for 0<k<=n/2.
Write x = n-k+1 (so k<=n/2 <=> k<x) and M(x,k) = max prime factor of x(x+1)...(x+k-1). For k<=n/2, P(n,k)=M(x,k) (Sylvester-Schur: the largest prime of the numerator exceeds k, so it survives division by k!). The pair is trivially fine when M>=x, so only "nonautomatic" pairs (M<x) matter.

## What is new
The site's own working report (July 2026) verified c=4649/10000 exhaustively for n<=5,000,000. I reproduced that run exactly (53,393,869 nonautomatic pairs, longest k=153, no violation) and extended it:

* RESULT A (computational). For every 3<=x<10^10 and 2<=k<x (i.e. every n<10^10 and 2<=k<=n/2) one has M(x,k) >= min(x, k^1.4649). Exact integer test M^10000 >= k^14649 on the per-(decade,k) minima: 0 violations over 180,348,126,187 nonautomatic pairs. The tightest pair is the known (n,k)=(10,3): P=5 vs 3^1.4649=4.9996.
* RESULT B (new profile). Excluding n<=10 (the only pairs with x<10 are (8,2),(8,3),(9,2), all with n<=10), the exponent is much better: for every 11<=n<10^10 one has P(n,k) >= min(n-k+1, k^1.5936) (exact test 13^10000>=5^15936 for the worst pair (x,k)=(24,5), M=13; next worst k=13, M=61, x=114, c=0.6027). The worst exponent c_min over pairs with x>=10^b grows steadily: 0.5937 (b=1), 0.6027 (b=2), 0.8641 (b=3), 1.1926 (b=4), 1.5355 (b=5), 1.7543 (b=6), 2.0247 (b=7), 2.3211 (b=8), 2.5848 (b=9). Full table in data/summary_1e10.txt.
* RESULT C (table). For each k=2..353, the least M among nonautomatic pairs with x<10^10 and the first x attaining it: data/table_minM_overall.csv (and per decade: data/table_minM_by_decade.csv). First values k=2..13: 3,5,13,13,41,47,59,61,61,61,61,61. These are "least over x<10^10", not proven true minima over all x.
* RESULT D (structure). Longest nonautomatic block per decade of x: k=3 (x=8), 7 (90), 19 (888), 35 (9552), 71 (31398), 113 (492114), 153 (4652354), 219 (47326694), 281 (436273010), 353 (4302407360). Pair counts per decade are in data/summary_1e10.txt.

## Lemma used for the independent check (elementary, proved)
For x>=3, k<x, every x+j (j<k) is < 2x, so a prime factor p>=x of x+j forces x+j=p. Hence (x,k) is nonautomatic iff [x,x+k-1] contains no prime iff 2<=k<=min(x-1, nextprime(x)-x). So #pairs = sum over prime gaps g of C(g-1,2) (restricted to the range). src/gapcount683.c counts pairs this way using only a prime sieve and gets exactly 180,348,126,187 pairs below 10^10 (and 1,354,839,071 below 10^8), longest block 353 at x=4,302,407,360, identical to the factorization-based scan. Consequence: nonautomatic blocks are exactly runs of composites, so the problem for large x is whether a prime-free run of length k can consist of numbers all with prime factors < k^(1+c); the scan says no for x<10^10.

## Method and checks
* src/scan683b.c: segmented sieve for the largest prime factor of every integer (divide out each prime <= sqrt, remaining cofactor is the largest prime), then for each x scan k upward until M>=x, record counts/longest/min M per (decade of x, k), and test M^10000 >= k^14649 in long double with margin 1e-6 (no near ties occurred; the nearest is (8,3) with 10000 ln5 - 14649 ln3 = 0.81). Run in 20 chunks of 5*10^8 (data/chunks/), merged by src/merge683.py (output data/summary_1e10.txt). About 1.2 CPU-hours.
* Reproduction of the site's range: data/web_range_5e6_check_scan683.txt (same 53,393,869 / 153).
* Exact integer arithmetic (Python big ints) for the final comparisons listed above.
* Independent blind review (review/): a Claude instance that saw only the definitions wrote two programs (prime-gap method and literal largest-prime-factor sieve) for x<10^8 and cross-checked with sympy brute force on all x<20000 plus 6,642 further x; every number (pair counts per decade, longest blocks, per-k minima for k=2..60) agrees with this scan. The prime-gap count to 10^10 above extends that agreement to the full range for the pair counts and longest block; the per-k minima beyond 10^8 rest on this scan alone.

## Limits (be careful)
Computational only for n<10^10; nothing for larger n and no uniform c. The scan cannot prove the conjecture (the problem needs one exponent for all n). Table C minima are minima over x<10^10 only.
Literature checked (not found): GitHub (no repo with this scan; a template repo "vibemathing/problem-um-ep-683" has no results), OEIS (sequence 3,5,13,13,41,47,59,61,... not present), the site's report (n<=5*10^6 only). arXiv was not reachable from this environment, so a recent arXiv paper could not be checked.

## Second session (independent recheck, 25 Dec 2026)
A separate Claude session, before publishing, checked:
* Re-running `src/merge683.py` on the 20 files in `data/chunks/` reproduces `data/summary_1e10.txt`
  byte for byte and `data/minM_all.json` exactly (352 values of k).
* Its own program (largest-prime-factor sieve, scanning k upward for every 3 ≤ x < 10^6): pair
  counts and longest blocks agree for every decade below 10^6; the 112 rows of
  `data/table_minM_overall.csv` whose first x is below 10^6 agree exactly, and no smaller M occurs
  below 10^6 for the other rows.
* Exact integer test M^10000 ≥ k^14649 holds for all 352 per-k minima in the table; also
  13^10000 ≥ 5^15936 and 5^10000 ≥ 3^14649.

Not checked in this session: the scan for x ≥ 10^6 (the chunk files were taken as given; neither
`scan683b.c` nor `gapcount683.c` was rebuilt or rerun). The compiled `src/gapcount683` binary in
the original package is not published here; build it from `src/gapcount683.c`.
