# A depth-12 wheel-admissible plateau with curvature 1

The [sharp binomial, nonnegative-first-fold curvature table](https://github.com/eliottcassidy2000/abstract-structures/blob/988c2bf6bee5dd69dec61a6e6637f948f26616bd/abstract-concepts/gilbreath-quadratic-plateau-sharp-monotone-curvature.md) allows two independent relaxations: change the period word, and allow the first fold to change sign. Both can lower the curvature. At height 3, depth 12 and integer coefficients, **curvature B=1 suffices**, instead of B=6 in the monotone binomial construction. The witness uses the actual absolute-value fold, not just Rule 90 parity.

## Explicit sign-changing rail

Use the convention from the [fixed quadratic site construction](https://github.com/eliottcassidy2000/abstract-structures/blob/fdc9b36522b6d3db89ae0eeeb5b3d0522673b248/abstract-concepts/gilbreath-quadratic-binary-site-infinite-admissible-plateaus.md):
```
u_i = 2[A i+B binom(i,2)+c(S_i−S_0)],     g_i = (u_(i+1)−u_i)/2.
```
Take A=4, B=1, c=3, and repeat the word 0010011101110111. The half-gaps are positive. The signed first-fold differences in one period are
```
4,−5,4,4,−2,1,−2,7,−2,1,−2,7,−2,1,−2,4.
```
Take absolute values and continue folding on the cyclic period. At depth 10 the row is (0,0,3,3) repeated; at depth 11 it is (0,3) repeated; at depth 12 it is identically 3. Since the original sites are infinite, this cyclic replay verifies every forward window, not a wraparound assumption about a finite prefix.

The exact all-wheel criterion applies to any periodic binary phase here. At 3 the two levels coincide since 3 divides c. At 5, 2cB=6 is a nonzero square; no larger nondegenerate odd prime obstructs. There is no odd prime dividing B. Scaling (A,B,c) by any positive integer h preserves the entire construction: prime divisors of h divide all offsets, while the other wheels only see an invertible scaling. Thus height 3h has a positively drifting infinite rail with B=h at depth 12. At height 3 the positive integer minimum is literally 1, without imposing any period constraint on the lower bound. We do not assert that scaled B=h is always minimal when h>1.

## Exact small census and separable effects

For every height c=1,…,8, every depth 5,…,14, all binary period-16 words were tested in increasing curvature. At each prime the infinite criterion depends on A only through divisibility by primes dividing B; an A>c satisfying those conditions always exists. The table therefore gives exact minima in the integer-coefficient period-16 model, including words of shorter period.

| Height | d=5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 3 | 3 | 3 | 3 | 3 | 3 | 3 | 3 | 3 | 3 |
| 2 | 6 | 6 | 6 | 6 | 6 | 6 | 6 | 6 | 6 | 6 |
| 3 | 4 | 4 | 4 | 4 | 4 | 4 | 4 | 1 | 4 | 4 |
| 4 | 12 | 3 | 12 | 12 | 3 | 3 | 3 | 3 | 12 | 3 |
| 5 | 6 | 3 | 6 | 6 | 6 | 3 | 6 | 3 | 6 | 3 |
| 6 | 3 | 3 | 3 | 3 | 3 | 3 | 3 | 2 | 3 | 3 |
| 7 | 9 | 6 | 9 | 9 | 9 | 6 | 9 | 6 | 9 | 6 |
| 8 | 9 | 6 | 9 | 9 | 6 | 6 | 6 | 6 | 9 | 6 |

- At (c,d)=(3,8), the alternative word 0011000110011011 gives B=4 with **no** negative signed first fold. This isolates the role of changing the phase, independently of permitting signs. Since it has a nonnegative first fold and every nonconstant periodic binary word has some signed second difference ≤−1, B≥c is then necessary. The wheel criterion excludes B=3 for c=3. Therefore B=4 is sharp among *all* nonnegative-first-fold periodic phases, not just period 16.
- At (c,d)=(4,6), the genuine sign-changing period-eight word 01010111 gives B=3 where the monotone binomial construction needs B=12. Wheel admissibility already forces 3|B here, so the smaller value is optimal among all periodic phases of this integer-coefficient model.
- At (c,d)=(3,12), the 16 attaining marked words at B=1 all have first-fold sign changes. Rotating the displayed word gives 16 distinct rotations, exhausting this exact period-16 census.

The [binary-site phase optimization](https://github.com/eliottcassidy2000/math/blob/59deaf0651e2874de1f27f101af88eeb4ce40cef/research/gilbreath-binary-plateau-typical-wheel-rate-and-depth21-optima.md) motivated freeing the phase before optimizing the carrier. The [three-wheel corridor](https://github.com/eliottcassidy2000/math/blob/556ad98ce109749ba1be144a5225b4486589b522/research/weil-gilbreath-three-nonuniform-levels-crt-ceiling.md) is a different example where relaxing a shape condition alters a sharp finite threshold. The [actual polynomial-corridor prime bound](https://github.com/eliottcassidy2000/math/blob/020d6419d7d14ba582c74ab78831c1e7c4a77d4b/research/littlewood-gilbreath-switching-polynomial-site-corridors.md) is the separate primality side of this comparison. These examples are infinite **wheel-admissible** rails, not consecutive primes or a result about the prime-2 wall.

## Replay

```js
const scan=(P,C,Dmax)=>{
const mod=(x,p)=>(x%p+p)%p,ok=(B,c)=>(c%3===0||B%3===0)&&(c%5===0||B%5===0||[1,4].includes(mod(2*c*B,5)));
let out={};
for(let c=1;c<=C;c++){
 let result=Array(Dmax+1).fill(null), todo=Dmax-4;
 for(let B=1;B<=2*c+8&&todo;B++)if(ok(B,c)){
  const row=new Int32Array(P),C0=[],count=Array(Dmax+1).fill(0),wit=Array(Dmax+1).fill(0),neg=Array(Dmax+1).fill(0);
  for(let m=1;m<(1<<P)-1;m++){
   let nminus=0;
   for(let i=0;i<P;i++){let x=B+c*((m>>((i+2)%P)&1)-2*(m>>((i+1)%P)&1)+(m>>i&1));row[i]=Math.abs(x);if(x<0)nminus++;}
   for(let k=1;k<=Dmax;k++){
    let eq=true;for(let i=1;i<P;i++)if(row[i]!==row[0]){eq=false;break;}
    if(eq){if(k>=5&&!result[k]&&row[0]===c){count[k]++;wit[k]=m;if(nminus)neg[k]++;}break;}
    let x=row[0];for(let i=0;i<P-1;i++)row[i]=Math.abs(row[i+1]-row[i]);row[P-1]=Math.abs(x-row[P-1]);
   }
  }
  for(let k=5;k<=Dmax;k++)if(count[k]){result[k]={B,count:count[k],neg:neg[k],word:Array.from({length:P},(_,i)=>wit[k]>>i&1).join("")};todo--;}
 }
 out[c]=result.slice(5);
}
return out;};
const actual=scan(16,8,14);
const expected=[[3,3,3,3,3,3,3,3,3,3],[6,6,6,6,6,6,6,6,6,6],[4,4,4,4,4,4,4,1,4,4],[12,3,12,12,3,3,3,3,12,3],[6,3,6,6,6,3,6,3,6,3],[3,3,3,3,3,3,3,2,3,3],[9,6,9,9,9,6,9,6,9,6],[9,6,9,9,6,6,6,6,9,6]];
for(let c=1;c<=8;c++)if(String(actual[c].map(x=>x.B))!==String(expected[c-1]))throw Error(c);
if(actual[3][7].count!==16||actual[3][7].neg!==16||actual[3][3].neg!==0)throw Error("sign/phase check");
```
