# Forward-repeat test for a finite Collatz join

Use the ordinary shortcut map T(n)=n/2 on even inputs and (3n+1)/2 on odd inputs. In the physical multi-join setting, take z as the join, incoming suffix lengths at most K, and a single outgoing path x_j=T^j(z) through time L. This adds a forward-repeat test to the incoming periodicity criterion. It does not address the existence of long cycles or divergent orbits.

- Any cross-identification of an incoming site of remaining length ℓ and outgoing site at time j, with ℓ+j>0, forces T^(ℓ+j)(z)=z. If z is periodic of least period d, the identification holds exactly if the incoming site is the cycle predecessor of z at depth ℓ and j≡−ℓ mod d. A cycle phase alone cannot identify an incoming arm that has not entered the cycle.
- Write b=x_L. There is a repeat among x₀,…,x_L if and only if b has least period d≤L and x_(L−d)=b. Indeed any repeat x_i=x_j yields a cycle entered by time i, with d dividing j−i. Then L−d≥i and the two final sites match. Conversely the displayed equality is already a repeat. This tests the entire outgoing arm with a terminal-period lookup and at most one equality, with no bank of pairwise affine roots.
- For both tests, only a finite cycle atlas through period max(K+L,L) is needed; if also checking repetitions between different incoming suffixes, their lengths differ by at most K. If z is nonperiodic, all unintended incoming and mixed identifications are absent. The forward arm still needs its own test because it may enter a cycle after z.

## Universal finite height guard

For a word of length d and a odd letters, T^d acts as (3^a x+c)/2^d on its legal inputs. A positive periodic fixed point requires 2^d>3^a and is c/(2^d−3^a). At fixed d,a, the largest c is 2^(d−a)(3^a−2^a), obtained by putting every even letter first. To verify this, swapping adjacent odd-even to even-odd raises the affine constant (the two local numerators are 3x+1 and 3x+2 over 4); later affine steps have positive slope. Thus let B_N be the maximum of these explicit fractions for 1≤d≤N, 0≤a≤d and 2^d>3^a. Every positive periodic state of least period at most N is bounded by B_N. In particular z>max(B_(K+L), 2^L B_L) guarantees no unintended repeats anywhere in the finite assembled diagram: the outgoing states are all at least z/2^L, and the incoming and cross tests only need z itself. Omit the outgoing term if L=0.

## Replay through period 20

The following exact enumeration checks 2,097,150 nonempty words. At each even length the only admissible fixed points are 1 and 2; at every odd length there are none. The enumeration is finite and not used to assert anything about higher periods.

    def scan(k=0, a=0, c=0, word=()):
        if k:
            delta = (1 << k) - 3**a
            if delta > 0 and c > 0 and c % delta == 0:
                z = x = c // delta
                seen = []
                for _ in range(k):
                    odd = x % 2
                    seen.append(odd)
                    x = (3*x+1)//2 if odd else x//2
                if x == z and tuple(seen) == word:
                    yield k, z
        if k < 20:
            yield from scan(k+1, a, c, word+(0,))
            yield from scan(k+1, a+1, 3*c+(1 << k), word+(1,))

Accordingly, if K+L≤20, z>2 rules out all incoming and cross repeats. If L≥2, an outgoing repeat still occurs exactly when x_(L−2) belongs to {1,2}. For L<2 no outgoing repeat occurs. This explains why a large physical join could be clean while its outgoing arm is not: the latter can enter the 1↔2 cycle later.
