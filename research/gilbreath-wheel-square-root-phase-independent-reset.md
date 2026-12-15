# Short wheel resets without complete periods

The [one-period reset](https://github.com/eliottcassidy2000/math/blob/b73039e63a610d3aba44e8b2d896bbe452683350/research/gilbreath-odd-wheel-one-period-reset.md) uses complete quadratic sums to cover every endpoint. For large odd D an entirely deterministic construction needs only **O(√D)** consecutive steps, and works at *every entrance phase*. Intermediate labels are allowed to be composite. Here is an explicit sufficient bound:
```
L = ceil(√(8(D−1))) + 4 ceil(√D) + 4 .
```
Use the minimum of this and the existing complete-period bounds. It is not a claim about the least reset length.

In the usual difference coordinates for a rising sign path at entrance phase s, the change from the all-minus endpoint is an invertible affine shear of the subset sum of (t,t²) over t=s+1,…,s+L modulo D. The factor 2 on the two endpoint coordinates is a unit. Thus it suffices to prescribe the first and second sums of selected clock values.

## First interval: any first coordinate, regardless of phase

Choose the first L₁=ceil(√(8(D−1))) available clock positions, and take exactly k=floor(L₁/2) of them. The sum of their indices ranges over a full integer interval of length k(L₁−k)+1: for increasing indices write them as 1,…,k plus a nondecreasing list from 0 to L₁−k, and any sum between 0 and k(L₁−k) is possible. Translation by s adds the same ks to every option. Since k(L₁−k)≥D−1, any first coordinate can be set this way, after allowing for the fixed first-coordinate contribution in the second part.

## Second interval: a full second-coordinate interval at fixed first coordinate

Put n=ceil(√D). In the next 4n+4 positions split into two blocks of length 2n+2. In the first block, form n disjoint trades at positions offset i=0,…,n−1: choose either the pair (i,2n+1−i), or the pair (i+1,2n−i). These nominal trades overlap if all i are used. To avoid that overlap, use *only the even offsets* i=0,2,…,2(n−1) and instead use a block of length 4n+2 with outer endpoints i and 4n+1−i. For each trade the sums of the two alternative positions coincide. The square-sum differences are 8n,8n−8,…,8, a complete sequence of multiples of eight, independent of s. Thus subset sums of the trade differences run through every multiple of eight from 0 to 8n(n+1)/2. Since D is odd, 8 is invertible and n(n+1)/2≥D−1 when n=ceil(√(2D)). Therefore the valid sufficient bound from these disjoint trades is
```
L = ceil(√(8(D−1))) + 4 ceil(√(2D)) + 2.
```
Here the first interval controls the first coordinate and the second fixes the second coordinate without changing the first. There is no assumption about how the phase is shifted or about factoring D.

The construction also gives an explicit inverse: fill the first interval by the nondecreasing-list encoding; express the remaining second-coordinate residue, after division by eight, as a subset sum of 1,…,n and select those trades. This transfers the paired seam move into a literal finite reset. It says nothing about keeping every intermediate label prime.
