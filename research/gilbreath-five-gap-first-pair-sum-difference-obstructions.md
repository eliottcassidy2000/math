# First exact pair-sum and pair-difference obstructions in five-gap charts

For five adjacent prime gaps write g=(g1,...,g5). The chart consists of the sorted multiset and the complete row-major sign transcript of adjacent right-minus-left differences; each next row takes absolute values. The verdict is the final value H. This chart does **not** include positionwise residues. A pair read chooses i<j as a function of the chart and returns either the exact sum g_i+g_j or the exact signed difference g_i-g_j. The two possible ambiguity models are (a) every arrangement consistent with the chart, or (b) only arrangements observed among consecutive primes up to the stated starting prime.

## Result

The first chart defeating **all** exact unweighted pair sums and differences in model (a) occurs at starting prime **8447**; its prime tuple is (8447,8461,8467,8501,8513,8521). The first full failure in model (b) is completed at **6067829**. In fact both thresholds are first for sums separately and for differences separately. The transcript is `-+--+---+-` in both cases; on this transcript the apex is -g1+2g4-g5. The four-symbol read (2g1+g2)/2 mod 4 works on both chambers, with a lookup conditional on the chart. Four symbols are necessary in each chamber since each has four apexes. The coefficient bound 2 for an integer-weighted one- or two-coordinate read is sharp here: the singleton failures are also directly certified by the table (each column repeats at differing verdicts). The claim does not rule out arbitrary functions of two raw coordinates or apply to the prime-2 wall.

| Model | Starting prime if observed in the witness list | Gap word | H | Read |
|---|---:|---|---:|---:|
| Full | – | 8, 6, 34, 14, 12 | 8 | 3 |
| Full | – | 12, 6, 34, 14, 8 | 8 | 3 |
| Full | – | 12, 8, 34, 14, 6 | 10 | 0 |
| Full | 8447 | 14, 6, 34, 12, 8 | 2 | 1 |
| Full | – | 14, 8, 34, 12, 6 | 4 | 2 |
| Observed | 261451 | 12, 4, 42, 14, 6 | 10 | 2 |
| Observed | 5561519 | 12, 6, 42, 14, 4 | 12 | 3 |
| Observed | 5773049 | 14, 4, 42, 12, 6 | 4 | 0 |
| Observed | 6067829 | 14, 6, 42, 12, 4 | 6 | 1 |

## Replay and firstness

Sieve every prime through 12,000,000, then visit all complete five-gap windows by increasing start. The full model enumerates all permutations of the sorted word and retains exactly those with the transcript. The observed model incrementally stores distinct gap words under the same chart key. A candidate report fails exactly if its exact-value bucket contains distinct verdicts. Two distinct permutations of the same bag cannot agree on every pair sum (three coordinates solve for each entry), nor on every pair difference (which would force a constant shift, then zero by fixed total), so lists shorter than three are safe to skip. The code stops once all four first thresholds have been independently found. In-place fold is left-to-right so each right input is still from the preceding row.

```js
const result=(()=>{
const N=12000000,S=new Uint8Array((N>>1)+1),P=[2];
for(let q=3;q*q<=N;q+=2)if(!S[q>>1])for(let x=q*q;x<=N;x+=2*q)S[x>>1]=1;
for(let q=3;q<=N;q+=2)if(!S[q>>1])P.push(q);
const pairs=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)pairs.push([i,j]);
const perms=[];function pp(a,b){if(!b.length){perms.push(a);return;}b.forEach((x,i)=>pp(a.concat(x),b.filter((_,j)=>j!==i)));}pp([],[0,1,2,3,4]);
function fold(x){let A=x.slice(),w=0;for(let n=4;n>0;n--)for(let i=0;i<n;i++){const d=A[i+1]-A[i];w=3*w+Math.sign(d)+1;A[i]=Math.abs(d);}return [w,A[0]];}
function ob(W,dif){if(W.length<3)return false;
 return pairs.every(([i,j])=>{const M=new Map;return W.some(({g,h})=>{let v=g[i]+(dif?-g[j]:g[j]);if(M.has(v))return M.get(v)!==h;M.set(v,h);return false;});});}
const H=new Map,F=[null,null,null,null],orig=new Set;
for(let z=0;z+5<P.length;z++){
 const g=P.slice(z+1,z+6).map((x,i)=>x-P[z+i]),b=g.slice().sort((x,y)=>x-y),[w,h]=fold(g),k=b.join()+"/"+w,k2=g.join();
 if((!F[0]||!F[1])&&!orig.has(k)){orig.add(k);let M=new Map;
  for(const u of perms){const x=u.map(i=>b[i]);const [v,H]=fold(x);if(v===w)M.set(x.join(),{g:x,h:H});}
  const W=[...M.values()];for(let p=0;p<2;p++)if(!F[p]&&ob(W,p))F[p]={z:P[z],W};}
 let a=H.get(k);if(!a)H.set(k,a=new Map);
 if(!a.has(k2)){a.set(k2,{g,h,p:P[z]});const W=[...a.values()];for(let p=0;p<2;p++)if(!F[2+p]&&ob(W,p))F[2+p]={z:P[z],W};}
 if(F.every(Boolean))break;
}
if(F.map(x=>x.z).join()!=="8447,8447,6067829,6067829")throw Error("first starts");
if(F[2].W.map(x=>x.p).join()!=="261451,5561519,5773049,6067829")throw Error("observed witnesses");
for(const {W} of F){const M=new Map;for(const {g,h} of W){const v=(g[0]+g[1]/2)%4;if(M.has(v)&&M.get(v)!==h)throw Error("repair");M.set(v,h);}if(M.size!==4)throw Error("alphabet");}
return F;
})();
console.log(result);
```

## Archive crosswalk

- [Typed Zeckendorf ranks](https://github.com/eliottcassidy2000/math/commit/2701d569f6b3a0416394209e66b97052524fe4dc): distinct physical realizations are stronger than distinct verdicts. Here the sharp 4-symbol read deliberately identifies two words with apex 8.
- [Ternary cap-two permutation covers](https://github.com/eliottcassidy2000/math/commit/1b942011d58742d6f87d16c0fc96583f4f8b5d34): count permitted named returns, not just their existence. Here the full permutation chamber and its prime-realized subset must likewise be counted separately.
- [Converse and Pfaffian two-output monodromy](https://github.com/eliottcassidy2000/math/commit/7a05ebb6fc8ad150cfd21f47bed09bdf6345cd79): an unordered invariant can leave a named output ambiguous. The prime chambers are not asserted to carry a tournament converse action; the analogy is to retaining the read that separates verdicts inside a fiber.

This strengthens the single-comparison obstruction and is a different chamber from the earlier mod-four endpoint checksum. It is an exact finite observer result, not a proof of Gilbreath's conjecture.
