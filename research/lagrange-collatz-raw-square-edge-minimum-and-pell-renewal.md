# Raw square-sum Collatz edges: separation four is sharp, with infinite Pell families

Two raw square edges are two ordinary accelerated odd-to-odd Collatz transitions on a single trajectory, each with square sum. [Fermat's exclusion theorem](https://github.com/eliottcassidy2000/each-problem/commit/73dc020efff57881e0c05091793470bf19ff94cc) rules out separations 1, 2, 3. The following literal witnesses establish **least separation 4**, and show separation 5 also occurs:
```
d=4: 10672725 → 125071 → 187607 → 281411 → 422117 → 79147
     guards (8,1,1,1,4), square roots (3286,708).
d=5: 67357050427029 → 3157361738767 → 4736042608151 → 7104063912227
       → 10656095868341 → 999008987657 → 749256740743
     guards (6,1,1,1,5,2), square roots (8397286,1322220).
```
Each listed x satisfies 3x+1=2^guard·next, with an odd next state; the endpoint sums equal the stated squares. An independent exhaustive scan below each displayed start verifies it is the least start for its separation. The scan enumerates 888 raw starters for the first height bound and 2,230,000 for the second. This is a finite proof of the minima **because actual witnesses furnish upper bounds**; no inference from searching beyond a fixed height is used for exclusion of separations 1–3.

## Every witness above renews at arbitrarily large starts

For the first square edge with guard j and root m, put A=2^j+3. Its destination is x_1=(3m²+1)/A. With the intervening guard word fixed, write x_d=(L x_1+C)/2^K where L=3^(d−1), K is the sum of those guards and C is the exact accumulated numerator. Let the second guard be k, root n, B=2^k+3. The equation for the second square is B x_d+1=2^k n². Therefore
```
P n²−Q m²=R,
P=A·2^(K+k), Q=3LB, R=B(L+AC)+A·2^K.
d=4: (P,Q,R)=(33152,1539,96084),    PQ=72²·9842.
d=5: (P,Q,R)=(68608,1701,48204),     PQ=288²·1407.
```
Write PQ=s²D and set U=P n, V=s m. Then U²−D V²=P R. The positive norm-one units for these two constructions can be taken as 2364893+23838√9842 and 3751+100√1407, respectively. Over the finite ring mod 2Ps each unit is invertible, so raise it to a power congruent to 1 there. Explicit exponents 795648 and 9879552 work, verified by modular squaring. Multiplying the witness U+V√D by successive powers of that resulting positive unit preserves the norm, keeps n integral and keeps m congruent modulo 2P=A·2^(K+k+1). In particular the first destination is unchanged modulo 2^(K+k+1). The full sequence of intermediate guards and the final guard is then unchanged: each exact division consumes its own written exponent and leaves enough low bits to ensure the next quotient is odd. The constructed x_0=m²−x_1 is odd and positive, as are all later states. Thus the two raw marks recur at offsets 4 and 5 in **infinitely many different starts**. This does not assert that a fixed trajectory has infinitely many marks.

## Exhaustive minimum scan

For x≤X the first even guard satisfies 2^j≤3X+1 and m²=x+x_1≤2X (an even guard is at least 2). Therefore scan every even m≤sqrt(2X) and every power of four ≤3X+1. Integrality of (3m²+1)/(2^j+3) gives every first raw edge. Follow the written number of steps and test the second square. For these two bounds all arithmetic on replay stays strictly below 2^53: even after the first edge, each accelerated step is bounded by x↦(3x+1)/2. All witness identities can also be checked directly as BigInts.
```js
const scan=(X,D)=>{let best=null,count=0;const max=Math.floor(Math.sqrt(2*X));for(let m=2;m<=max;m+=2){const s=m*m, num=3*s+1;for(let pow=4;pow<=3*X+1;pow*=4){const A=pow+3;if(A>num)break;if(num%A!==0)continue;let y=num/A, x=s-y;if(x<1||x>X)continue;count++;const v=[x,y];for(let d=1;d<=D;d++){let z=3*y+1, k=0;while(z%2===0){z/=2;k++;}v.push(z);if(d===D&&k%2===0){const n=Math.round(Math.sqrt(y+z));if(n*n===y+z&&(!best||x<best.x))best={x,m,n,v};}y=z;}}} return {X,D,max,count,best};};
for(const [x,d] of [[10672725,4],[67357050427029,5]]) {
  const z=scan(x,d);
  if(z.best?.x!==x || z.count!==(d===4?888:2230000)) throw Error("minimum");
  console.log(z);
}
function mul([a,b],[c,d],D,M) {return [(a*c+D*b*d)%M,(a*d+b*c)%M];}
for(let [D,M,u,v,n] of [[9842n,4773888n,2364893n,23838n,795648n],
                       [1407n,39518208n,3751n,100n,9879552n]]) {
  if(u*u-D*v*v!==1n) throw Error("nonunit");
  let r=[1n,0n], w=[u%M,v%M];
  for(;n;n>>=1n,w=mul(w,w,D,M)) if(n&1n)r=mul(r,w,D,M);
  if(r[0]!==1n||r[1]!==0n)throw Error("non-return");
}
```

Three archive reads: [the original 8–9 square-sum carrier](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/chanpak_middle_out_square_sum_20261122/SQUARE-SUM.md#L1-L42) separates raw edges from the centered tapes; [S293's neutral entrance conveyor](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/session293_cycle_returns_20261113/README.md#L7-L32) motivates keeping the named endpoint through a renewal; [S295's selective-port filtration](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/session295_construction_atlas_20261113/README.md#L7-L32) is the analogue of keeping all intermediate guard residues so a formal norm witness is physical. These are literal Collatz marks, unlike the inverse-duration congruence times whose arbitrary translated patterns were [decoded separately](https://github.com/eliottcassidy2000/math/commit/f96096669647a342deeeb0322d06fe82c61c519b).

Plasma resumed [polynomial samples L1161–1223](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/polynomial_samples.tex#L1161-L1223), where finite count grids must be chosen successively and the union bound cannot be replaced by conditioning on the previous grid observation. Random read [inverse duration L975–1008](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/inverse_duration.tex#L975-L1008), where selected units in slot residues distinguish two lifts. These passages are not inputs to the Pell proof. The least separation result is not a claim about universal descent.
