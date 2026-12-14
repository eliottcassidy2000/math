# Strict comparison signs fix a finite skipped history even if some reports fail

The [three-sign rank certificate](https://github.com/eliottcassidy2000/math/blob/667890503f35dd51df19156dc0b766d0a06f3922/research/gilbreath_prime_subsequence_rank_automaton_three_sign_certificate_20261214.md) for the 45-label prime tape used two actual ties. Those are informative but fragile: equality is not a strict chamber boundary condition one can perturb. Here test only positive or negative genuine comparisons. Allow a candidate subsequence's comparison to tie without rejecting it. In this **weak** comparison rule only the opposite nonzero sign rejects. The same finite optimum holds under the exact rule, which rejects a candidate tie as well.

The finite class is 45 retained labels starting 2,3, exactly 21 omissions, all labels match the genuine prefix modulo 8, final two successors genuine. There are 636 histories. Ignore all earlier wall tests. Measure comparison depth from the labels, so depth 2 compares adjacent ordinary gaps. For marks at each listed depth or shallower, the result is:

| Number of opposite signs required for every candidate | First feasible depth, even with all signs available | Minimum number of distinct signs at that depth |
| ---: | ---: | ---: |
| 1 | 5 | 5 |
| 2 | 6 | 8 |
| 3 | 11 | 11 |

Thus eight strict comparisons suffice even if any one report is dropped. Eleven suffice if two reports are dropped, or if one is flipped and the checker allows one disagreement. Indeed, if every candidate disagrees on at least r reported positions, s erasures and e sign errors cannot make it fit with at most e mismatches when s+2e<r. Candidate ties are treated as matches against either sign in this separation bound, so it remains conservative. These are marks read directly on actual consecutive primes, not extra check channels combining already computed reports. The tested adversaries are genuine-prime subsequences, not arbitrary integer tapes.

For r=2 and depth 6, an explicit optimum is given below. The endpoint is the last prime of the genuine window, which has d+1 input labels when the depth is d. Its corresponding candidate window is addressed by the same indices, not by the same numerical endpoint.

| Genuine last label | Depth | Sign |
|---:|---:|:---|
| 191 | 5 | − |
| 193 | 6 | + |
| 173 | 4 | − |
| 179 | 3 | − |
| 181 | 2 | − |
| 173 | 6 | − |
| 181 | 3 | + |
| 191 | 6 | + |

## Exact minimum verification

Enumerate nondecreasing lags with the rank, residue and terminal locks. For each genuine nonzero mark record the set of candidates with opposite sign (weak version), or all disagreeing signs (exact version). A mark set is an r-fold cover of 636 candidates. Count coverage up to r using one bitset per threshold. Reject an impossible depth by combining every available mark. For the budget check, choose any candidate still below r and branch on every unused mark rejecting that candidate. Every completion must take at least one such mark, so rejecting every branch is conclusive. Identical rejection masks need at most r representatives, since selecting more than r cannot raise any relevant coverage. Memoize selected mark sets; the current coverage is a function of that set. The replay prints all optimal witness windows. This uses the raw structural separation idea of the [Pascal report-distance frontier](https://github.com/eliottcassidy2000/abstract-structures/blob/948a18c0669ebdecdb6a0a06a8f24dfc05c7f74c/abstract-concepts/pascal-report-distance-three-paid-exact-prefix-frontier.md) but applies it before encoding, to the admissible physical alternative histories.

These are finite exclusions, not a proof of a consecutive-prime wall law, prime-sign independence, or uniform parity and odd-prime divisibility run bounds.

```js

function sieve(N){let B=new Uint8Array(N+1),P=[];for(let p=2;p<=N;p++)if(!B[p]){P.push(p);for(let q=p*p;q<=N;q+=p)B[q]=1}return P}
function edge(a){let z=[];for(let r=1;a.length>1;r++){let b=a.at(-1)-a.at(-2);z[r]=[Math.sign(b),Math.abs(b)];a=a.slice(1).map((v,i)=>Math.abs(v-a[i]))}return z}
const P=sieve(5000),n=45,K=21,C=2,M=8,D=11;
let paths=[];function dfs(S,i){if(i===n){paths.push(S);return}for(let h=S.at(-1);h<=K;h++){if(i>=n-C-1&&h!==K||i>=n-C&&h!==S.at(-1)||(P[i+h]-P[i])%M)continue;dfs(S.concat(h),i+1)}}dfs([0,0],2);
const marks=[];
for(let i=1;i<n;i++)for(let d=2;d<=Math.min(i,D);d++){
 let ref=edge(P.slice(i-d,i+1))[d][0];if(!ref)continue;let exact=0n,closed=0n;
 for(let j=0;j<paths.length;j++){let x=paths[j].slice(i-d,i+1).map((s,z)=>P[i-d+z+s]);let v=edge(x)[d][0];
 if(v!==ref)exact|=1n<<BigInt(j);if(v===-ref)closed|=1n<<BigInt(j)}
 if(exact)marks.push({i,d,ref,exact,closed});}
const full=(1n<<BigInt(paths.length))-1n;
const print=x=>[x.i,x.d,x.ref,P.slice(x.i-x.d,x.i+1)];

function test(A,req,kmax,key){
 let B=[],seen=new Map();for(const m of A)if(m[key]){const l=seen.get(m[key])??0;if(l<req){B.push(m);seen.set(m[key],l+1);}}
 let reachable=Array(req).fill(0n);
 function add(S,b){let z=S.slice();for(let t=req-1;t>=1;t--)z[t]|=z[t-1]&b;z[0]|=b;return z;}
 for(const m of B)reachable=add(reachable,m[key]);
 if(reachable.at(-1)!==full)return {possible:false};
 const opts=[];for(let i=0;i<paths.length;i++){const b=1n<<BigInt(i);opts.push([b,B.map((m,j)=>m[key]&b?j:-1).filter(j=>j>=0)]);}opts.sort((a,b)=>a[1].length-b[1].length);
 let calls=0;
 for(let k=req;k<=kmax;k++){
  const cache=new Set;
  function go(S,used,ss){calls++;if(S.at(-1)===full)return ss;if(ss.length===k||cache.has(used))return null;cache.add(used);
   let pick=null,slack=Infinity;
   for(const [b,L] of opts)if(!(S.at(-1)&b)){let got=0;while(got<req&&(S[got]&b))got++;const r=req-got;
    if(r>k-ss.length)return null;const V=L.filter(j=>!(used>>BigInt(j)&1n)), s=V.length-r;if(s<0)return null;if(s<slack){pick=V;slack=s;}
   }
   for(const j of pick){const f=go(add(S,B[j][key]),used|(1n<<BigInt(j)),ss.concat(j));if(f)return f;}
   return null;
  }
  const y=go(Array(req).fill(0n),0n,[]);if(y)return{k,calls,sol:y.map(j=>print(B[j]))};
 }
 return{calls};
}

const out=[];
for(const key of ['exact','closed']){
 let row=[];
 for(const [d,r,k] of [[4,1,5],[5,1,5],[5,2,8],[6,2,8],[10,3,11],[11,3,11]]){
  row.push(test(marks.filter(m=>m.d<=d),r,k,key));
 }
 if(row.map(x=>x.k??(x.possible===false?'none':'search-failed')).join()!=='none,5,none,8,none,11'||paths.length!==636)throw Error('cover');
 out.push({key,row});
}
console.log(out);

```
