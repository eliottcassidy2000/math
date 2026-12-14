# A rank automaton for genuine-prime subsequences and a three-sign exclusion

The [genuine shallow frontier](https://github.com/eliottcassidy2000/abstract-structures/blob/0a05f93317bb085fe045c095d3f545973288759a/abstract-concepts/genuine-shallow-fold-signs-prefix-frontier.md) stores actual recent gap edits for a synthetic tape. The [terminal rank-collar obstruction](https://github.com/eliottcassidy2000/math/blob/07e815d9a1caa1c6aa0e90b731dc4445ea098358/research/gilbreath_terminal_prime_collar_rank_skip_wheel_bound_20261214.md) instead operates on actual prime ranks, but only on the terminal collar. Combining them gives a finite-state count of full genuine-prime **subsequence** histories with arbitrary shallow gate marks and a bounded omission budget. Prime labels here are not independently selected from a wheel: all come from the given consecutive prime list.

Let p start at 2 (or at the first prime of a chosen interval), and let q_i=p_(i+s_i) for 0=s_0≤s_1≤⋯≤s_(n−1)≤K. Then s_i counts the omissions so far. Any prefix lock or label lock is a restriction on s_i. A wheel lock is p_(i+s_i)≡p_i mod M, and a genuine successor at edge i is exactly s_i=s_(i−1). A terminal C-edge collar requires equality at each of these edges; if the total omission count H is prescribed, every shift from index n−C−1 onward is simply H.

Write D for the maximum marked depth measured from labels and take D≥1 (use D=1 if there are no fold marks). At step i, keep the last D shifts, padding the initial state with zeroes. For each next shift h≥s_(i−1), the (D+1)-tuple determines every new rightmost absolute-difference gate up to depth D, including its height and the sign of the right input minus left input. Test only the marks that end at i, then drop the oldest shift. A bound on a gap or a congruence on the rightmost height may likewise be tested on that transition. Every complete path corresponds to exactly one subsequence: previous data discarded at a merge have no effect on future tests. Thus Boolean transfer tests feasibility, ordinary nonnegative-integer matrix multiplication counts, and marked transitions can also be retained for traceback.

The state counts are at most binomial(K+D,D). Per column the candidate transitions are at most binomial(K+D+1,D+1), the number of nondecreasing (D+1)-tuples in [0,K]. Reconstructing the triangular right edge takes O(D²) arithmetic per candidate. This bound is independent of maximal physical gap size, and does not depend exponentially on the number of marked gates. Zero signs are equality constraints, not an arbitrary branch choice. Full-depth walls are **not** local in this memory: the count is an upper filter, not an exact test for constraints on higher walls. Any survivors can be replayed with the full triangle. This finite lemma has no assumption of prime-sign independence; [Shiu's theorem](https://academic.oup.com/jlms/article-abstract/61/2/359/870705) supplies actual runs of arbitrarily many congruent primes, so a uniform constant cap on those unconditioned runs would not be appropriate.

## An exact separating certificate on primes

Use 45 retained labels, start 2,3, match the genuine labels mod 8, have exactly 21 omissions through the endpoint and require the final two links genuine. This contains the previously found apex-five witness with the true prefix through 151 ([source and full wall replay](https://github.com/eliottcassidy2000/math/blob/76b92a426d70a54219fea5d39005f8b05ce13118/research/gilbreath_prime_deletion_cost_barrier_and_exact_minimum_21_20261214.md)). Ignore all wall constraints in counting. There are **636** histories. When all signs through depths 2, 3, 4 are matched to the genuine tape, the respective survivor counts are **2, 1, 0**. The depth-three survivor takes the entire true prefix through 181 and appends 311,313,317. Its last wall value is 89, so global shallow-sign agreement alone at depth three does not enforce a unit wall on these displaced labels.

Only three signs are needed to exclude all 636 (input windows named by the true labels):

| Depth | Genuine labels in window | Required comparison sign | Survivors so far |
|---|---|---:|---:|
| 2 | 167, 173, 179 | 0 | 96 |
| 2 | 173, 179, 181 | − | 2 |
| 4 | 167, 173, 179, 181, 191 | 0 | 0 |

Among the signs of **all** gates of depth at most 4 on this 45-label prefix, no one or two exclude every history; there are nine excluding triples. Exhaustive bit-set union certifies minimality. The zero-shift genuine word is not in this fixed-positive-cost family and matches each mark by construction. This gives a small authentic sign certificate against this skipped-history class, not a statement about the all-prime wall at arbitrary depth.

## Exact replay (JavaScript)

The dynamic program is cross-checked against exhaustive enumeration in 6,720 small cases. The final independent enumeration obtains the exact sparse certificate and its minimality.

```js

function sieve(N){let B=new Uint8Array(N+1),P=[];for(let p=2;p<=N;p++)if(!B[p]){P.push(p);for(let q=p*p;q<=N;q+=p)B[q]=1}return P}
function edge(a){let z=[];for(let r=1;a.length>1;r++){let b=a.at(-1)-a.at(-2);z[r]=[Math.sign(b),Math.abs(b)];a=a.slice(1).map((v,i)=>Math.abs(v-a[i]))}return z}
function setup(P,n,D){return Array.from({length:n},(_,i)=>edge(P.slice(Math.max(0,i-D),i+1)))}
function dp(P,n,K,M,D,C=0,H=null,mode=0,L=1){
 const ref=setup(P,n,D), key=S=>S.join(','), root=Array(Math.max(1,D)).fill(0);
 let F=new Map([[key(root),[root,1n]]]),max=1,edges=0,I=0;
 for(let i=1;i<n;i++){
  let G=new Map();
  for(const [S,b] of F.values())for(let h=S.at(-1);h<=K;h++){
   if(i<L&&h||H!==null&&i>=n-C-1&&h!==H||i>=n-C&&h!==S.at(-1)|| (P[i+h]-P[i])%M)continue;
   edges++;
   let j=Math.max(0,i-D),v=Math.min(i,D);
   const x=S.slice(S.length-v).map((s,t)=>P[j+t+s]).concat(P[i+h]),z=edge(x);
   if(z.some((y,d)=>d>=2&&(mode===1?y[1]:y[0])!==ref[i][d][mode]))continue;
   I++;
   const Q=S.concat(h).slice(-Math.max(1,D)), k=key(Q);
   if(G.has(k))G.get(k)[1]+=b;else G.set(k,[Q,b]);
  }
  F=G;max=Math.max(max,F.size)
 }
 return [Array.from(F.values()).reduce((a,[s,b])=>a+b,0n),max,edges,I];
}
function brute(P,n,K,M,D,C,H,mode,L){const R=setup(P,n,D);let cnt=0n;function go(A,s,i){
 if(i===n){cnt++;return}
 for(let h=s;h<=K;h++){if(i<L&&h||H!==null&&i>=n-C-1&&h!==H||i>=n-C&&h!==s||(P[i+h]-P[i])%M)continue;let Q=A.concat(P[i+h]);
 if(edge(Q.slice(-D-1)).some((z,d)=>d>=2&&z[mode]!==R[i][d][mode]))continue;go(Q,h,i+1)}
 }go([P[0]],0,1);return cnt;}
const P=sieve(5000);let checks=0;
for(let a=0;a<8;a++)for(let n=4;n<9;n++)for(let K=0;K<=6;K++)for(let D=0;D<=3;D++)for(const C of [0,1,2])for(const M of [2,8]){
 let p=P.slice(a),H=K%2?K:null, mode=a%2,L=1+a%3;
 if(dp(p,n,K,M,D,C,H,mode,L)[0]!==brute(p,n,K,M,D,C,H,mode,L))throw Error('mismatch');checks++;
}
let rec=[];for(const [n,K,M,C,H,L] of [[45,21,8,2,21,36],[45,21,8,2,null,2],[70,40,8,3,40,20],[80,60,8,4,60,21],[120,100,8,4,null,20],[45,21,8,2,21,2],[60,32,8,2,null,10]]) {
 let row=[n,K,M,C,H,L]; for(const d of [0,2,3,4,5])row.push(dp(P,n,K,M,d,C,H,0,L).map(String));rec.push(row);
} if(checks!==6720 || rec[5].slice(6).map(r=>r[0]).join()!=='636,2,1,0,0')throw Error('rank counts'); console.log({checks,rec});

{
const n=45,K=21,C=2,M=8,D=4;
let paths=[];function dfs(S,i){if(i===n){paths.push(S);return}for(let h=S.at(-1);h<=K;h++){if(i>=n-C-1&&h!==K||i>=n-C&&h!==S.at(-1)||(P[i+h]-P[i])%M)continue;dfs(S.concat(h),i+1)}}dfs([0,0],2);
const R=setup(P,n,D),marks=[];
for(let i=1;i<n;i++)for(let d=2;d<=Math.min(i,D);d++){
 let mask=0n;for(let j=0;j<paths.length;j++){
  let x=paths[j].slice(i-d,i+1).map((s,z)=>P[i-d+z+s]);
  if(edge(x)[d][0]!==R[i][d][0])mask|=1n<<BigInt(j);
 }
 marks.push({i,d,mask,x:P.slice(i-d,i+1),ref:R[i][d]});
}
const full=(1n<<BigInt(paths.length))-1n;
function covers(maxD){const a=marks.filter(m=>m.d<=maxD&&m.mask);let best=[];for(let t=1;t<=3;t++){function go(i,b,T){if(b===full){best.push(T);return}if(T.length===t)return;for(;i<a.length;i++)if((b|a[i].mask)!==b)go(i+1,b|a[i].mask,T.concat(a[i]))}go(0,0n,[]);if(best.length)return {t,L:best.length,best:best.slice(0,6).map(xs=>xs.map(({mask,...x})=>x))};}return null;}
let survivor=paths.filter((s,j)=>!marks.some(m=>m.d<=3&&(m.mask>>BigInt(j)&1n))).map(s=>s.map((h,i)=>P[i+h]));

const pick=[[40,2],[41,2],[42,4]];let m=0n,counts=[paths.length];
for(const [i,d] of pick){
 m|=marks.find(x=>x.i===i&&x.d===d).mask;
 counts.push(paths.filter((_,j)=>!(m>>BigInt(j)&1n)).length);
}
const best=covers(4);
if(counts.join()!=='636,96,2,0'||best.t!==3||best.L!==9||
 survivor.length!==1||survivor[0].slice(-4).join()!=='181,311,313,317'||
 edge(survivor[0]).at(-1)[1]!==89)throw Error('sparse certificate');
}
```
