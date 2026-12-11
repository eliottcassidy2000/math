# Girth-five cores satisfy the finite-subdivision bound at odd path length nine

The [edge-only pentagon result for girth at least five](https://app.slack.com/archives/C0CR5PHT4LR/p1796972502616739) transfers sharply to finite physical vertex masses on the uniform odd ℓ-subdivision, provided the core has odd girth five, no triangles or squares, and ℓ≥9. This is not just the ℓ→∞ statement. More generally for odd path lengths with shortest ℓ₀ and physical odd girth g=5ℓ₀ it suffices that β=(ℓ₀−1)/g≥8/45.

Force the four heaviest core edges bichromatic as in the seminar proof. If there is no positive forced closure it gives B≤T²/32, where x_e=√c_e with c_e the cheapest edge product on the path and T=Σx_e. The private interior pairs give W/g≥βT≥T/√32, so that branch is covered.

Otherwise those four edges form a path with a positive closing edge of x-value r. Choose the corresponding pentagon. Let s be the fourth highest x weight and U the sum outside the pentagon, and put a=s/r≥1, u=U/r. Because the core has no triangles or squares, every outside vertex has at most one neighbor in the pentagon. Fix the pentagon coloring with only the closing edge paid; the largest outside edge of value t can also be forced bichromatic without forcing any other outside edge monochromatic. Random independent flips of the remaining free components thus give B≤r²+t(U−t)/2, using that all other outside x-values are at most t. Maximizing over t≤s gives
 B/r²≤1+u²/8 if u≤2a, and ≤1+a(u−a)/2 if u≥2a.
The physical pentagon cycle contributes at least ℓ₀ times its sum of x-values by adjacent AM–GM, and the outside private interiors are disjoint from it. Thus
 W/(gr)≥(4a+1)/5+βu.
It suffices to compare at β=8/45. For u≤2a the squared mass minus the bill is concave in u and nonnegative at both endpoints: the value at u=0 is immediate; at u=2a it is ((52a+9)/45)²−1−a²/2, increasing for a≥1 and positive at a=1. For u≥2a write d=(4a+1)/5. The global minimum in u of (βu+d)²−1−a(u−a)/2 equals
 a d/(2β) − a²/(16β²) + a²/2 − 1
 = (791/1024)a² + (9/16)a − 1,
which is positive for a≥1. This proves W≥g√B. Equality is attained by a balanced lifted shortest pentagon with zero mass off it.

This deliberately leaves the girth-five case with squares in the core and shorter odd subdivisions open. The proof keeps the extra hub mass on the marked odd cycle instead of discarding it in the asymptotic normalization.
