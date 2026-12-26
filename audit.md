# Audit of the arguments and computations

## Geometry

The Fourier convention uses turns, so no factor of 2π enters Parseval. The sum over nonzero separations includes both signs. At half filling, the on-site connected density correlation is 1/4, and the off-site correlations have combined magnitude 1/4. The squared sum is also the variance over momentum transfer of the static structure factor per site.

In the equality argument, a suspected shortest adjacent gap which fails to be an integer multiple of a cannot have an opposite-sign contribution to its atom in the second derivative. Such a contribution would span several shorter gaps. The exceptional candidate 1−a is excluded by the total length of all remaining gaps. R = 1 is excluded in the open question and gives equality at half filling.

For the grid enumeration, write h = 1−4ν(1−ν)/R. The geometric bound times 48/R² equals 1−6h+8h√h−3h². The checker compares a nonnegative rational quantity with 8h√h by squaring. It uses the gcd of the endpoint offsets with the period to identify the coarsest aligned grid. A constant directed difference count on that grid implies equality. Every equality case has grid spacing a, and its nonzero atom at a ensures that a is also the coarsest spacing.

## Approximation construction

The quadratic character is odd, giving a purely imaginary discrete character transform. The small real part left over comes from the missing zero residue. The boundary pairs, in contrast, are even under reflection apart from at most two special indices and a possible fixed point. Keeping equal signs in a reflected pair is essential for the improved imaginary part estimate. Moving four ends together keeps the total occupied length fixed.

The variance estimates use independence between groups only. The exceptional deterministic ends are included in the mean error. The fourth-moment estimate counts at most two distinct group indices in each nonvanishing term. In the frequency sum, the bound on the unsigned endpoint sum is periodic in modulus. No pointwise square-root cancellation for this sum is needed. For all sufficiently large primes the displacements preserve the cyclic order. The bound for the linear term of the excess uses this order and the shortest resulting spacing.

At multiples of p the uniformly moved ends add coherently. The original indicator has zero Fourier coefficient there. This difference explains why bounding only a fixed set of low Fourier modes would miss the main error of uniform expansion. The randomized construction has an expectation bound, sufficient to give an existence result. It gives an upper estimate on the subsequence 4R−1 prime, and no matching universal lower correction.

## Numerical acceptance

For general inputs the verifier checks that all ends remain ordered and that the filled length is exactly one half. It sweeps all off-diagonal directed differences with signed multiplicities. Initial value, final value, opposite slopes at the two ends of a period and integrated mean are checked exactly. The lower enclosure of a uses an integer upper approximation to the square root with error at most 10^(−50), and the bound is increasing in a for 0 < a < 1/2. For moved cost m and uniform cost u with m < u, the ratio (m−l)/(u−l) is decreasing in l. Using a lower enclosure of L_R thus errs on the strict side.

After 116 malformed or out-of-range inputs, the negative controls also use fourteen valid lists with zero displacement. Those have ratio one and must fail. The independent FFT calculation is diagnostic. Its finite integer arrays count at most 1,407,840 cells per grid, so the quadratic integer accumulations fit signed 64-bit arithmetic. The rational endpoint calculation uses arbitrary-size integers.
