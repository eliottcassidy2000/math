# Ranked shores give exact induced rainbow guard gap caps

The [sharp span table](https://github.com/eliottcassidy2000/math/blob/d9cc5e96a0973920d464bf4e4267e6af8b66a418/research/gilbreath-two-hit-first-rainbow-cycle-spans-6-8-10.md) minimizes the span while allowing other edges. Here we minimize the **largest adjacent gap** and require the whole eligible guard graph to be one rainbow cycle. These are different optimization problems.

| Sites | Smallest full gap cap | One all-wheel-admissible half-slot word |
|---:|---:|:---|
| 4 | 74 | 0,6,43,67 |
| 6 | 74 | 0,6,36,73,97,115 |
| 8 | 122 | 0,6,24,48,109,145,175,181 |
| 10 | 108 | 0,12,24,60,102,151,205,259,265,271 |

The bounds are unconditional for the geometry and for any actual consecutive-prime occurrence. Sharpness for consecutive primes is conditional on Dickson, by the fixed-offset construction in the [six-site note](https://github.com/eliottcassidy2000/math/blob/e2f3510a1bcda2c56539a6a2f2d1cb11627795ed/research/littlewood-gilbreath-induced-six-cycle-sharp-gap-cap.md). The eight-site cap is *larger* than the ten-site cap, although the smallest physical spans increase. In the ten-site minimizer the largest gap is not at the middle seam.

## An exact geometric screen before any primality tests

Put the left shore in ascending order x_0,…,x_(m−1) and the right shore in ascending order y_0,…,y_(m−1). Temporarily allow every cross edge with length >H/2, without prime labels. This nested-neighborhood graph has a spanning cycle if and only if

    y_(i−1) − x_i > H/2  for every 1≤i<m.

Necessity: every nonempty proper subset of one shore in a spanning cycle needs at least one more neighbor than it has vertices. Otherwise both cycle edges at each neighbor are exhausted inside the subset and the cycle is disconnected. Apply this to x_i,…,x_(m−1). Its entire neighborhood is the suffix of y adjacent to x_i, because the neighborhoods are nested. Having at least m−i+1 neighbors is exactly the claimed inequality. Sufficiency: take x_0,y_0,x_1,y_1,…,x_(m−1),y_(m−1),x_0. The tested inequalities give the interleaving edges, and monotonicity gives the remaining ones. This is the rank-preserving screen: it does not assert that this interleaving has prime or distinct edge lengths.

All guards are odd and different from 3: there are at least four distinct prime lengths within (H/2,H], impossible for H≤6. Along a guard the parity and, on an admissible set, the mod-3 class both change. Connectivity forces one class mod 6 per shore. Therefore all intra-shore adjacent gaps are positive multiples of 6, and the central gap g is 1 or 5 mod 6. Write y_j=x_(m−1)+g+z_j, where x_0=z_0=0. The screen gives the exact lower bound on integral g:

    g ≥ x_(m−1)+z_(m−1) − 2 min_{1≤i<m}(x_(m−1)+z_(i−1)−x_i) + 1.

Then primality, unique labels, degree two, connectedness, and the remaining wheel tests operate on the same coordinates. An actual prime window starting at 3 is exceptional for the mod-3 reasoning but is harmless: the first 4, 6, 8, and 10 odd-prime prefixes ending at 11, 17, 23, and 31 respectively have fewer than the requisite numbers of eligible prime lengths, by trial division.

## Exact replay

The input caps bound every half-gap. At each m, reflecting permits keeping a left shore no wider than the right. The candidate sets at the first cap, with that convention, have sizes 2, 1, 1, 1. Edge additions must be checked too; retaining a cycle while ignoring extra eligible guards does not certify this problem.

```js
const P=new Uint8Array(2000).fill(1);P[0]=P[1]=0;
for(let f=2;f*f<P.length;f++)if(P[f])for(let j=f*f;j<P.length;j+=f)P[j]=0;
const search=(m,B)=>{const shores=[],a=[0]; function gen(i,c){if(i===m){shores.push([a.slice(),c]);return;}for(let g=6;g<=B;g+=6){a[i]=a[i-1]+g;gen(i+1,Math.max(c,g));}}gen(1,0); let best=B+1, out=[], geometric=0;
const deg=new Uint8Array(m*2), flags=new Uint16Array(m*2), L=new Uint16Array(m*2);
for(const [x,xc] of shores)for(const [z,zc] of shores){
 const width=x[m-1],R=z[m-1],sc=Math.max(xc,zc);if(width>R||sc>best)continue;
 let min=Infinity;for(let i=1;i<m;i++)min=Math.min(min,width+z[i-1]-x[i]);
 const low=Math.max(1,width+R-2*min+1);
 for(let g=low+(low%2===0);g<=Math.min(best,B);g+=2){
  if(g%3===0)continue;
  const H=width+g+R;if(2*width>=H||2*(width+g)<=H)continue;geometric++;
  let k=0;deg.fill(0);flags.fill(0);
  grid:for(let i=0;i<m;i++)for(let j=0;j<m;j++){
    const q=width+g+z[j]-x[i];if(2*q<=H||!P[q])continue;
    if(++deg[i]>2||++deg[m+j]>2){k=-1;break grid;}
    for(let s=0;s<k;s++)if(L[s]===q){k=-1;break grid;}L[k++]=q;flags[i]|=1<<(m+j);flags[m+j]|=1<<i;
  }
  if(k!==2*m)continue;
  let seen=1,old=0;while(old!==seen){old=seen;for(let i=0;i<2*m;i++)if(seen&(1<<i))seen|=flags[i];}if(seen!==(1<<(2*m))-1)continue;
  const v=x.concat(z.map(t=>t+width+g));if([3,5,7].some(p=>p<=2*m&&new Set(v.map(t=>t%p)).size===p))continue;
  const c=Math.max(sc,g);if(c<best){best=c;out=[];}out.push(v);
 }
}
return {m,best,out,geometric};};
const results=[search(2,37),search(3,37),search(4,61),search(5,54)];
if(results.map(x=>x.best).join()!=="37,37,61,54" ||
   results.map(x=>x.out.length).join()!=="2,1,1,1")throw Error("cap or census");
console.log(results);
```

This imposes no claim on arbitrary long narrow-height words in the [deterministic Gilbreath reduction](https://arxiv.org/html/2607.08712v1#S1.SS4). In particular a tape can admit a guard cycle among selected sites with intervening unmarked prime sites. The obstruction applies to the gap word **between the marked sites**; it bounds ordinary consecutive-prime gaps only when there are no such extra prime sites.
