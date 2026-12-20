# Exact unbounded middle-gap tests: Pascal tail, integer chambers and the rooted wall

A nonnegative integer half-gap at position j of any depth-d absolute-difference cone may be left unread. Its apex eventually has slope either zero or one: it is **eventually constant if and only if** binom(d,j) is even. In particular every even-depth midpoint can be handled with a finite, computed cutoff, even if there is no bound at all on its replacement. This is an exact local relaxation, not a prime-gap bound, renewal argument, or proof of Gilbreath.

## The cutoff

Keep pairs (s,b) for the eventual affine cell value sz+b, where z is the unread gap. Start with (1,0) at j and (0,a_i) everywhere else. Across each edge let u=s_left−s_right and v=b_left−b_right. If u=0, output (0,|v|); otherwise output (1,uv) and increase the common cutoff T to max(T,−uv). Begin T=0. Induction gives all eventual affine formulas simultaneously for z≥T: when u is nonzero it is ±1, and its chosen sign is correct even at a tie at T. Slopes therefore evolve by XOR, and the apex slope is the specified Pascal coefficient modulo two. Crude unconditional check: if the fixed entries are bounded by M, intercepts after row r have modulus ≤2^r M, and T≤2^d M. The actual cutoff from the signed recurrence is much smaller in the experiments.

A second exact method merges integer affine intervals from the two parents. On a common interval the difference is affine, so there is at most one sign switch; evaluate both integer endpoints after splitting. If the slope is zero at infinity, this gives the exact maximum for every nonnegative integer z. Compare against independent direct folding at every integer from 0 to T and one constant tail. Unlike relaxation to real-valued gaps, this does not charge a hot excursion strictly between neighboring integer replacements. The affine pieces are just integer restrictions, not claims about the interpolation.

## Consecutive-prime results

Primes from 3 through 100,000. The ballot comparator is the published sharp reflection roof on **the raw mirror differences**; first-row and sharper comparison trees are not included in that column. Zero is allowed for the replacement, even though the actual gap is positive.

| depth | cones | raw ballot certifies ≤1 | exact unread center certifies ≤1 | maximum calculated cutoff |
|---:|---:|---:|---:|---:|
| 4 | 9586 | 309 | 951 | 104 |
| 6 | 9584 | 33 | 2448 | 104 |
| 8 | 9582 | 10 | 491 | 230 |
| 10 | 9580 | 2 | 3603 | 233 |
| 12 | 9578 | 2 | 2306 | 233 |
| 14 | 9576 | 0 | 5514 | 233 |
| 16 | 9574 | 0 | 513 | 452 |

For the **fixed root at prime 3**, independently changing only the middle half-gap on each of the 40 even-depth cones from 2 to 80 leaves 32 of the 40 apices ≤1 for every replacement. This is directly relevant to the original leading-one wall: after taking differences of the prime list the wall starts at 1 and the rest is twice the half-gap triangle. A binary half-gap cell adjacent to the wall leaves the wall at 1, provided it has survived up to that row. This test omits neither odd depths nor any of the eight failures from that proof obligation. The eight even depths at which the *relaxed* test fails are 12, 16, 32, 40, 64, 68, 72, 80; none is an actual prime counterexample.

At depth 12 on the rooted window 3–47, all replacements z≥11 give apex zero, as does the true half-gap 2. But z=5 gives apex 2. Thus even a cold **entire infinite tail** does not certify erasure. At depth 14 on the rooted window 3–59, the raw reflection roof is 1,599 and the exact apex is 1 for every nonnegative integer replacement. For that cone the lower windows still need their own certificates; this local calculation does not permit arbitrary simultaneous edits.

## Novelty and archive crosswalk

- [Hadamard's sharp reflection roof](https://github.com/eliottcassidy2000/math/blob/71ff3dbd4c555b07562807f7aa2bb67ec7d08629/research/hadamard-gilbreath-all-depth-sharp-reflection-roof.md) prices mirror mismatch. [Hardy's five-cell classification](https://github.com/eliottcassidy2000/math/blob/e5f52c762ffd1da5905d8593fc5a979c9efa61ad/research/hardy-gilbreath-five-cell-exact-center-erasure.md) and [Heraclitus's depth-six rational test](https://github.com/eliottcassidy2000/math/blob/1d28e01b368f1ccbff8b697a44753615cd33a0e1/research/heraclitus-gilbreath-depth-six-integer-only-center-cooling.md) already establish exact examples. The new comparison here is the all-depth Pascal-tail cutoff and the rooted/bulk census, with a rooted bounded-band obstruction.
- The atlas [across-fold seam](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/cross-fold-seams) says to track a shared comparison before taking marginal bounds; that suggests keeping a single variable on both shores. [Staircase address and survival](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md) distinguishes a surviving route from its height, motivating separate slope and intercept.
- [March dihedral tournament geometry](https://github.com/eliottcassidy2000/math/commit/f7a3a3cf9756721ce1fded3894deeb71eb14180f): retain the reflection action before passing to a scalar observable. A Walsh decomposition of orientations does not transfer to nonlinear absolute heights.
- [March opposite sheets in the tournament twist plane](https://github.com/eliottcassidy2000/math/commit/0632fe391bc50694c4359d59279c18b98af96937): keep the two branch labels; this motivates testing bounded chambers instead of inferring them from the final branch. The numerical twist angle itself does not transfer.
- [June dyadic gate ladder for Erdős #592](https://github.com/eliottcassidy2000/math/commit/f0abaf9bdcfa7aa43a1a4a84322c60dada02d3e8): distinguish a finite certificate from the infinite assembly step. The prime-2 wall would need every gate, not a collection of bulk or even-depth wins.

## Replay (JavaScript)

```js
function peak(a){
 const n=a.length-1,h=n/2; let s=a.map((_,i)=>+(i===h)),b=a.map((x,i)=>i===h?0:x),T=0, prev=a.map((_,i)=>[[0,s[i],b[i]]]);
 for(let r=n;r>0;r--){
   const ns=[],nb=[], nxt=[];
   for(let i=0;i<r;i++){
    const u=s[i]-s[i+1],v=b[i]-b[i+1];
    ns[i]=Math.abs(u);nb[i]=u?u*v:Math.abs(v); if(u) T=Math.max(T,-u*v);
    let j=0,k=0;const p=prev[i],q=prev[i+1],out=[];
    function put(L,g,f){let y=out[out.length-1];if(y&&y[1]===g&&y[2]===f)return;out.push([L,g,f]);}
    while(j<p.length&&k<q.length){
      const [x,g,f]=p[j],[y,G,F]=q[k],L=Math.max(x,y);
      const P=p[j+1]?.[0]??Infinity,Q=q[k+1]?.[0]??Infinity,R=Math.min(P,Q),w=g-G,c=f-F,z=w*L+c;
      const sign=z===0?(w<0?-1:1):Math.sign(z);
      put(L,sign*w,sign*c);
      if(w&&sign*w<0){const X=Math.floor(-c/w)+1;if(X<R)put(X,-sign*w,-sign*c);}
      if(P===R)j++;if(Q===R)k++;
    }
    nxt[i]=out;
   }
   s=ns;b=nb;prev=nxt;
 }
 if(s[0]||prev[0].at(-1)[1]||b[0]!==prev[0].at(-1)[2]) throw Error('tail');
 let M=0,W=0;prev[0].forEach(([L,g,f],i)=>{for(const x of [L,(prev[0][i+1]?.[0]??(L+1))-1])if(g*x+f>M){M=g*x+f;W=x}});
 return [M,W,T,prev[0]];
}
function ballot(a){let m=a.length-1,row=a.map((x,i)=>Math.abs(x-a[m-i]));for(let r=m;r>1;r--){const y=new Array(r).fill(0);for(let i=0;2*i<r-1;i++)y[i]=y[r-1-i]=row[i]+row[i+1];row=y;}return row[0];}
function apex(a){while(a.length>1)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));return a[0];}
function primes(N){let is=new Uint8Array(N+1),out=[];for(let i=2;i<=N;i++)if(!is[i]){out.push(i);for(let k=i*i;k<=N;k+=i)is[k]=1;}return out;}
function census(N){const p=primes(N).slice(1);const gaps=p.slice(1).map((x,i)=>(x-p[i])/2),rows=[];
for(const d of [4,6,8,10,12,14,16]){const n=d+1,rec={d,total:0,ballot:0,exact:0,first:null,tailFirst:null,maxpieces:0};
 for(let i=0;i+n<=gaps.length;i++){
 const a=gaps.slice(i,i+n),b=ballot(a),[m,w,T,s]=peak(a);
 if(m>b||apex(a)!==(s.findLast(([L])=>L<=a[d/2])?.slice(1).reduce((q,v,j)=>j?q+v:v*a[d/2],0)))throw Error([a,m,b,s]);
 rec.total++;if(b<=1)rec.ballot++;if(m<=1)rec.exact++;
 if(m<=1&&b>1&&!rec.first)rec.first={primes:p.slice(i,i+n+1),a,b,m,w,T,s};
 if(m>1&&s.at(-1)[2]<=1&&apex(a)<=1&&!rec.tailFirst)rec.tailFirst={p:p[i],a,b,m,w,T,s};
 rec.maxpieces=Math.max(rec.maxpieces,s.length);
 }
 rows.push(rec);
}
return rows;
}
console.log(census(100000).map(x=>[x.d,x.total,x.ballot,x.exact]));
const p=primes(1000).slice(1),g=p.slice(1).map((x,i)=>(x-p[i])/2);
const bad=[];for(let d=2;d<=80;d+=2){
 const a=g.slice(0,d+1),[m,z,T]=peak(a);
 if(apex(a)>1)throw Error("actual rooted gap");
 const brute=Math.max(...Array.from({length:T+1},(_,x)=>apex(a.map((v,i)=>i===d/2?x:v))));
 if(brute!==m)throw Error([d,m,brute]);
 if(m>1)bad.push([d,z,m,T]);
}console.log(bad);
```
