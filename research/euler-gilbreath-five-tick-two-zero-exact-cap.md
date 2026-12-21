# The five-tick zero tail has an exact rectangular cap

The [four-tick normal form](./gilbreath-sharp-four-tick-rectangular-last-reflection-cap.md) cannot simply be iterated. For five ancestors with last two identically zero, there is nevertheless a unique coordinatewise smallest cap vector attaining any prescribed positive integer H:
```
h=ceil(H/2),     (A,B,C,D,E)=(H+2h, ceil((H+3h)/2), h, 0, 0).
```
Thus on this boundary face the exact maximum is the largest H meeting those three inequalities (or zero). For H even the smallest first cap is 2H; for H odd it is 2H+1. The first examples are (3,2,1), (4,3,1), (7,5,2), (8,5,2), (11,7,3). The claim is about a positive height after a last reflection and four non-reflections, not unrestricted Gilbreath or a wider prime certificate.

## Necessity

Let the ancestors be (a,b,c,0,0). The first differences from b are p=|b-c|, q=|p-c| and r=|q-c|. Those from a are u=|a-b|, v=|u-p|, w=|v-q|, z=|w-r|. The formal terminal height is G=a-u-v-w-z; a nonzero initial value at the last reflection can only lower the actual height. In particular any branch reaching H has G≥H. Since a-u≤b, v+w≥q and w+z≥r, we have G≤b-max(q,r). Also a≥G+p+r since u+v≥p and w+z≥r.

* If b<c then q=b, so G≤0.
* If c≤b≤2c then p=b-c, q=2c-b and r=b-c. Hence G≤min(2(b-c),c); this gives c≥G, b≥c+ceil(G/2) and a≥G+2(b-c)≥2G. Modulo two, G≡a: the absolute-difference rows reduce to Pascal rows, and their sum through depth four has polynomial 1+S³+S⁴, with both rightmost ancestors zero. Thus a≥G+2ceil(G/2). The b bound is at least ceil((G+3ceil(G/2))/2), since c≥G≥ceil(G/2).
* If b≥2c then q=b-2c and r=|b-3c|. The G inequality gives G≤2c and G≤2b-3c. Also p+r≥2c, giving a≥G+2c.

These bounds are nondecreasing in G, so they hold at H.

## Sufficiency

Put c=h, b=ceil((H+3h)/2), a=H+2h. Then 2h≤b≤3h. Put ε=2b−H−3h, either zero or one. Directly v=ε, q=b−2h, r=3h−b≥0. Since q-r=ε+(H−2h), the difference w=|ε−q| is either r or r−1 (if r=0 it is zero); in particular w+z=r. Therefore the formal score is b−ε−r=H. Set the main initial height to zero; its first update is a>0, then all four subtractions stay positive since their final value is H. This realizes the required branch at the minimal caps simultaneously.

The stronger information is local: having two consecutive zero caps can still support nonzero resets; the exact synchronization is not captured by a single ancestor or by the four-tick one-pulse representation.
