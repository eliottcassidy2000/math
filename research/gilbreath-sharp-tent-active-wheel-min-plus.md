# Polynomial min-plus slopes with a fixed set of active wheels

The [fully divisible tent walk](https://github.com/eliottcassidy2000/math/blob/678e8ccdf5a721e484dc2eac1c88522e57234aec/research/gilbreath-tent-fully-divisible-slopes-polynomial-min-plus.md) extends to any fixed set of *active* odd wheel primes. Active means q∤s; all other odd wheel primes divide s. If their product is M, the exact minimum shape sum, hence the eventual scale slope, is computable in O(d³ M³) operations and O(d² M) memory. This is polynomial in the tent parameter d for fixed M; it is not polynomial in log M, and does not assert prime occurrence.

## Product-state recurrence

At active wheels divide each prime label by the unit s. Then every normalized label is governed by its entrance x modulo M, the common normalized translation m modulo M, and the signed shape. With a height h just read and current label residue r after that read, a shift of size a takes h to h' = h±a and r to r'=r+2(m+h') mod M. Keep only residues that are units modulo M. Include the initial entrance x, the first height, both plateau steps of size zero, and the last label. The additive cost is the sum of heights. Initialize each h with its first-label transition x→x+2(m+h) and cost h; retain the cheaper cost for a repeated (h,r) at the same layer. Sweep m and unit x, or for a marked entrance use only the required normalized residues x. The recurrence never merges paths with different entrance or translation before their entire wheel test is complete.

Translation of a nonnegative height word down by its minimum a changes the normalized m to m+a and preserves every label. Therefore a global minimizer has minimum zero in the unmarked-translation optimization, and total variation d(d+1) bounds all normalized heights. Conversely each normalized sign word admissible under this test gives compatible actual wheel translations by CRT: m_actual≡s m at active primes, and m_actual≡0 at the others. CRT lifts the entrance as well, or keeps it if marked compatibly. At primes larger than the number of labels no full wheel cover is possible. Every feasible word's least translation is periodic in the scale modulo the full wheel product; eventually the least shape sum gives the exact leading slope 2T. No assertion is made about the least onset.

## Results

| d | Active {3} slope | Active {5} slope | Active {3,5} slope |
|---:|---:|---:|---:|
| 3 | 48 | 16 | 48 |
| 5 | 62 | 50 | 62 |
| 7 | 170 | 78 | 176 |
| 11 | 352 | 216 | 352 |
| 13 | 538 | 358 | 668 |
| 17 | 936 | 552 | 1914 |

The mod-17 active pair is not priced by either wheel alone or by adding their separate penalties: the full-divisibility slope is 472, and 936+552−472=1016, far below the joint slope 1914. At d=97, leaving only the 3-wheel active raises the slope from **14146 to 34424**. These are shape minima, not independent matching probabilities.

## Replay

The small direct check tests against all words at 23 width/active-set combinations. The traced width-37 witness for the active pair costs 957 in normalized half-span before translations, keeps a single entrance and translation throughout, and is directly validated against the wheel.

```js
function slope(d,Q){
 const M=Q.reduce((a,b)=>a*b,1),H=d*(d+1),C=1e12, inc=[0,...Array.from({length:d},(_,i)=>i+1),...Array.from({length:d},(_,i)=>d-i),0];
 // Work modulo M with CRT. Good means all constituent residues are nonzero.
 const good=Array.from({length:M},(_,r)=>Q.every(q=>r%q!==0));let best=C, pair=[], witness=null;
 const a=new Float64Array((H+1)*M),b=new Float64Array((H+1)*M);
 for(let m=0;m<M;m++){
  const plus=Array.from({length:M},(_,h)=>2*(h+m)%M);
  for(let x=0;x<M;x++){
   if(!good[x])continue;
   a.fill(C);
   for(let h=0;h<=H;h++){const r=(x+plus[h%M])%M;if(good[r])a[h*M+r]=h;}
   let A=a,B=b;
   for(let t of inc){
    B.fill(C);
    for(let h=0;h<=H;h++){
     const low=h>=t?(h-t)*M:-1, high=t&&h+t<=H?(h+t)*M:-1, ph=plus[h%M], row=h*M;
     for(let r=0;r<M;r++){
      if(!good[r])continue;
      let old=r-ph;if(old<0)old+=M;if(!good[old])continue;
      let z=Math.min(low<0?C:A[low+old],high<0?C:A[high+old]);if(z<C&&z+h<=best)B[row+r]=z+h;
     }
    }
    [A,B]=[B,A];
   }
   let v=C;for(let j=0;j<A.length;j++)if(A[j]<v)v=A[j];
   if(v<best){best=v;pair=[];}if(v===best&&v<C)pair.push([m,x]);
  }
 }
 return [d,best,pair.length,pair[0]];
}

function witness(d,Q,m,x){
const M=Q.reduce((a,b)=>a*b,1),H=d*(d+1),C=1e12,L=[0,...Array.from({length:d},(_,i)=>i+1),...Array.from({length:d},(_,i)=>d-i),0],g=r=>Q.every(q=>r%q);
let A=new Float64Array((H+1)*M).fill(C),parents=[];
for(let h=0;h<=H;h++){const r=(x+2*(m+h))%M;if(g(r))A[h*M+r]=h;}
for(const t of L){const B=new Float64Array(A.length).fill(C),from=new Int32Array(A.length).fill(-1);
 for(let h=0;h<=H;h++)for(let r=0;r<M;r++)if(g(r)&&A[h*M+r]<C)
 for(const k of t?[h-t,h+t]:[h])if(k>=0&&k<=H){const u=(r+2*(m+k))%M,j=k*M+u;
 if(g(u)&&A[h*M+r]+k<B[j]){B[j]=A[h*M+r]+k;from[j]=h*M+r;}}
 parents.push(from);A=B;
}
let j=0;for(let k=1;k<A.length;k++)if(A[k]<A[j])j=k;
const T=A[j],z=[Math.floor(j/M)];for(let k=parents.length-1;k>=0;k--){j=parents[k][j];z.push(Math.floor(j/M));}z.reverse();
let r=x,v=[x];for(const h of z)v.push(r=(r+2*(m+h))%M);
if(Math.min(...z)!==0||z.reduce((a,b)=>a+b,0)!==T||!v.every(g)||L.some((t,i)=>Math.abs(z[i]-z[i+1])!==t))throw Error("witness");
return {d,Q,m,x,T,z,v};}
function enumerated(d,Q){
 const S=[0,...Array.from({length:d},(_,i)=>i+1),...Array.from({length:d},(_,i)=>d-i),0];
 let ans=Infinity;
 for(let w=0;w<(1<<(2*d));w++){
  let z=[0],j=0;for(const t of S)z.push(z.at(-1)+(t?((w>>j++&1)?t:-t):0));
  const h=Math.min(...z);z=z.map(x=>x-h);const T=z.reduce((a,b)=>a+b,0);
  if(T>=ans)continue;
  if(Q.every(q=>Array.from({length:q},(_,u)=>u).some(m=>{
    let r=0,seen=1;for(const x of z){r=(r+2*(x+m))%q;seen|=1<<r;}
    return seen!==(1<<q)-1;
  })))ans=T;
 }
 return ans;
}
const ds=[3,5,7,11,13,17];
const expected=[[24,8,24],[31,25,31],[85,39,88],[176,108,176],[269,179,334],[468,276,957]];
const got=ds.map(d=>[[3],[5],[3,5]].map(Q=>slope(d,Q)[1]));
if(String(got)!==String(expected)||slope(97,[3])[1]!==17212)throw Error("slope");
for(const d of [1,2,3,4,5])for(const Q of [[3],[5],[3,5],[3,7],[5,7]]){
 if(Q.at(-1)>2*d+4)continue;
 if(slope(d,Q)[1]!==enumerated(d,Q))throw Error("enumeration");
}
const z=witness(17,[3,5],12,7);
if(z.T!==957)throw Error("witness");
console.log(got,z);
```

## Archive transfers

- [Factorial-suffix carry automaton](https://github.com/eliottcassidy2000/math/commit/cb47e3be370e1e18826d663936d5e6b5c6a50bce): carry a state that predicts the next local test, rather than only a histogram of previous carries. Here the extra state is the current common CRT residue.
- [Mod-three Farey automaton](https://github.com/eliottcassidy2000/math/commit/2d897edba352e73ebbe1719a367eaacb7383373c): keep a marked modular phase when switching from an integer recursion to a residue transfer. No Farey ordering is imposed on the tent.
- [Catalan critical spine blocks](https://github.com/eliottcassidy2000/math/commit/b2cfb11c2089ebb1312bf1f5c448d48ea43f3dda): a nonnegative height path is useful but does not determine its modular admissibility without a second state.
- [Edge-eight spike witness with reset](https://github.com/eliottcassidy2000/math/commit/2f594e3f7a64d1ff1ca92d01e03a759fadbd2dd6): both transfers retain the state at the splice. A repeated reset witness there proves an infinite lower bound; the tent recurrence here computes the exact finite optimization for each d, not an all-depth spike bound.
