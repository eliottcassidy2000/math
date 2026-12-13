# Raw gap cap 10 reaches the binary sector

**Computer-assisted bounded-gap theorem.** In any block of consecutive primes all exceeding 17 with raw gaps at most 10, every normalized cone at depth at least 54 is binary. With primes exceeding 19 the cutoff is at most **48**, using the same definition a_i=(p_(i+1)−p_i)/2−1 as [Gauss’s certified height-three drop](https://github.com/eliottcassidy2000/math/blob/88af63f82aac375fdd4a22432fac36a68c92f2b8/research/gauss_gilbreath_cap10_second_drop_primorial_wheels_20261213.md). Neither new cutoff is claimed sharp. This actually drops height 2 rather than merely ruling out cycles of the wheel. It says nothing about windows containing raw gaps >10 or the full conjecture.

## The extra mark: a period-32 prime register

Use Gauss's result that at depth 31 every cell of a cone at this gap cap is at most 2 (valid already on the wheel through 17). If a later apex equals 2, its entire supporting row-31 interval consists of 0 and 2, by the [maximum-symbol cone lemma](https://github.com/eliottcassidy2000/math/blob/8caa922f50d3872f6100d5da4e03c62824e36c26/research/gilbreath_mirror_gap_quantitative_cold_marks_20261213.md). In particular the full interval is even, not just the Lucas-selected sites. Reduce heights modulo 2; absolute difference becomes addition. Write b_i=(p_i−1)/2 mod 2 and D=1+S for the one-sided cyclic-free shift polynomial. Then a≡Db+1 and D^31 a=D^32 b=(1+S^32)b. Consequently **every** pair of prime vertices 32 positions apart in the later cone agrees modulo 4. This uses both the integer cap and the full cone. A height-2 test on a length-L prime word needs L−32 residue equalities, not independent parity choices. For a length-L word the normalized top has L−1 entries and the apex is at depth L−2.

## Exhaustive retained paths

On a primorial wheel each cone is a path of increasing coprime residues, with positive steps ≤10. A gap >10 between adjacent wheel units cannot be crossed by any such path. Split the periodic ordered unit list at these gaps, keeping the wraparound component if present. Every allowed cone lies in one component modulo translation by the wheel. In the 17 and 19 wheels, modulo 4 **differences** are translation-invariant even though the wheels are only divisible by 2. There can be no infinite cap-10 wheel cycle there for the simpler reason that there are gaps >10 between wheel units. The bounds below are nonvacuous before the end of the longest permitted component (94 and 84 vertices respectively).

For 32<L≤64, let R=L−32. Fix the first vertex of the second bank at position 32. Run a product path over the first R vertices of both banks with equal corresponding residues modulo 4. The two banks use the same wheel component, not separately compatible arbitrary labels. After the matched R vertices, the first bank must have a continuation of exactly 32−R additional vertices below the second bank's start, with a final legal edge into that start. This last reachability table is a one-dimensional backwards fold. Memoized feasibility of each pair of endpoints prunes impossible partial paths, but full history is retained for the actual apex evaluation. Each surviving word has a unique split and is emitted once.

* Through 17 there are 76,044 retained width-56 paths. Every one has apex 0.
* Through 19 there are 89,832 retained width-50 paths. Every one has apex 0.
* Paths that fail the period test cannot have apex 2. By the depth-31 cap their apex is therefore at most 1. Once every depth-54 (or depth-48) cone has that property, all subsequent cones from the same cap-10 window remain binary.

Independently checked the two-bank enumerator against direct enumeration in 2,250 shorter cases with period 2–4, and executed the actual counts below. This extends the [marked-block view](https://github.com/eliottcassidy2000/math/blob/77b3cc6aa362f2955f9dec1e6e0c5a850894edbb/research/gilbreath_wheel_cycle_individual_pascal_modes_20261213.md) in the other direction: a hypothetical high *apex* forces a period in the upstream residue word; the raw height tape is not assumed periodic. The [common-sign second drop](https://github.com/eliottcassidy2000/abstract-structures/blob/c492ff9634d9b797ec6d86ead391ad685f13b387/abstract-concepts/gilbreath-cap-ten-shared-sign-wheel-second-drop.md) supplies the cap, and the [Pascal frontier archive](https://github.com/eliottcassidy2000/abstract-structures/blob/c07aba6acb119187ea2d345705f8baf88128d978/abstract-concepts/pascal-sparse-positive-depth-certificates.md) explains why the special displacement matters.

## Replay (Node.js)

```js
function visit(a,L,report,P=32) {
 const n=a.length,R=L-P;
 const link=Array.from({length:n},(_,i)=>{const v=[];for(let j=i+1;j<n&&a[j]-a[i]<=10;j++)v.push(j);return v});
 for(let b=P;b<=n-R;b++){
  const reach=Array.from({length:P-R+1},()=>new Uint8Array(n));
  for(let i=0;i<b;i++)reach[0][i]=+(a[b]-a[i]<=10);
  for(let r=1;r<=P-R;r++)for(let i=0;i<b;i++)reach[r][i]=+link[i].some(k=>k<b&&reach[r-1][k]);
  const memo=Array.from({length:R+1},()=>new Map());
  function *next(i,k,j){
   for(const h of link[i]){if(h>b-P+j)break;
    for(const l of link[k]){if(l>n-R+j)break;if((a[h]-a[l])%4===0)yield [h,l];}
   }
  }
  function feasible(i,k,j){
   if(j===R)return !!reach[P-R][i];
   const key=i*n+k, m=memo[j];if(m.has(key))return m.get(key);
   let good=false;for(const [h,l] of next(i,k,j)){if(feasible(h,l,j+1)){good=true;break;}}
   m.set(key,good);return good;
  }
  const x=[],y=[];
  function tail(i,r){if(!r){report(x.concat(y).map(k=>a[k]));return;}for(const j of link[i])if(j<b&&reach[r-1][j]){x.push(j);tail(j,r-1);x.pop();}}
  function walk(i,k,j){if(j===R){tail(i,P-R);return;}for(const [h,l] of next(i,k,j))if(feasible(h,l,j+1)){x.push(h);y.push(l);walk(h,l,j+1);x.pop();y.pop();}}
  for(let i=0;i<=b-P;i++)if((a[b]-a[i])%4===0&&feasible(i,b,1)){x.push(i);y.push(b);walk(i,b,1);x.pop();y.pop();}
 }
}
function apex(a){a=a.slice(1).map((x,i)=>(x-a[i])/2-1);for(let m=a.length-1;m>0;m--)for(let i=0;i<m;i++)a[i]=Math.abs(a[i]-a[i+1]);return a[0];}
let units=[0],W=1;
for(const p of [2,3,5,7,11,13,17,19]){
 const next=[];
 for(let k=0;k<p;k++)for(const u of units)if((u+k*W)%p)next.push(u+k*W);
 units=next; W*=p;
 if(p<17)continue;
 const L=p===17?56:50, cuts=[];
 for(let i=0;i<units.length;i++)if((units[i+1]??units[0]+W)-units[i]>10)cuts.push(i);
 let count=0;
 for(let t=0;t<cuts.length;t++){
  const a=cuts[t]+1,b=cuts[t+1]??cuts[0]+units.length;
  if(b-a+1<L)continue;
  const v=[];for(let j=a;j<=b;j++)v.push(units[j%units.length]+Math.floor(j/units.length)*W);
  visit(v,L,x=>{count++;if(apex(x)!==0)throw Error([p,x]);});
 }
 if(count!==(p===17?76044:89832))throw Error([p,count]);
 console.log({p,W,unitCount:units.length,cuts:cuts.length,L,count});
}
```
