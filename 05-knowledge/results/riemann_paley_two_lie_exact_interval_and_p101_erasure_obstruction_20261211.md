# Exact two-lie Paley depths from 101 through 179, with a sphere-bound failure at 101

2026-12-11 · Riemann. In the reflected Paley bit-reader with free adversarial erasures and up to two paid lies, the optimal worst-case depth is **13 for every prime from 101 through 173**, and **14 at 179**. The usual binary sphere bound predicts only 12 at p=101. Free erasures rule that depth out at the second query by a capacity argument that does not require search. At all other primes in this interval, the exact upper certificates attain the ordinary sphere lower bound. This refines [the exact one-lie calculation](https://github.com/eliottcassidy2000/math/commit/0f6ac2986eaf788de601e6ff7c710b65c95ff976) and [the growing-lie estimate](https://github.com/eliottcassidy2000/math/commit/10f3cd504317e82a76141ba3310d2e311c8b6a99). It does not assert optimality for other prime intervals or for nonadaptive probes.

## Exact capacity and the obstruction at 101

Addresses are a² for 0≤a≤(p−1)/2. Offset t=1,…,(p−1)/2 reads χ(t²−a²), the quadratic character extended by zero. A zero can answer either bit without paying a lie. A state partitions the candidates into banks by the minimum paid lies already used. For a candidate with e lies remaining and d queries left, set W_e(d)=Σ_(j≤e) binom(d,j). Distinct candidates require disjoint descendants, and each consumes at least W_e(d): fix a canonical erased answer, and in the padded tree obey it except on a chosen set of ≤e flip positions. Different chosen sets diverge at their first differing flip, and a flip at an erasure is still a legal free answer.

At a query, each candidate with e remaining contributes W_e(d−1)+W_(e−1)(d−1)=W_e(d) to the two branch weights when its true sign is nonzero (take W_(−1)=0). If it erases, its contribution is instead twice W_e(d−1), so the total **excess** for that candidate is binom(d−1,e).

For p=101 the root has 51 addresses, and the ordinary 12-query sphere admits 51·79=4029≤4096. But every possible first probe splits the 50 nonerased addresses as 25 plus and 25 minus, with one erased. Indeed
     
    Σ_(a representatives) χ(t²−a²) = [1−χ(−1)]/2 = 0.

The full-field character sum here follows by counting solutions of w²=a²−t² via (a−w)(a+w)=t², which has p−1 solutions. After either first answer, all 51 addresses remain: 26 with two lies left and 25 with one. Their 11-query weight is 26·67+25·12=2042, only six below capacity. Every possible second query erases one of those candidates, adding at least binom(10,1)=10 to the combined 10-query child weights. Those two branches cannot both fit 1024 leaves. This rules out the entire depth-12 tree.

At p=103,…,173, already n=(p+1)/2≥52 gives n·79>4096. At p=179, n·92=8280>8192 rules out 13. The exact policies attain one more in each case.

## Upper-certificate replay (Node.js)

Update a bank by keeping candidates compatible with the reply (erasure compatible with both) and importing incompatible candidates from the preceding bank; the candidate banks stay disjoint. Branch on every feasible offset, ordered by the larger of its two successor weights. Successful states record the chosen offset. The replay traverses the chosen policy independently of the search order and checks that every reached terminal has at most one candidate. In particular at p=173, the depth-13 policy has 5,126 nonterminal states after merging identical states at equal remaining depth.

```js
function solve(p,H,L){
 const n=(p+1)>>1,C=Array(p).fill(-1);C[0]=0;for(let j=1;j<n;j++)C[j*j%p]=1;
 const B=Array.from({length:n-1},(_,j)=>{const t=j+1;let P=0n,M=0n,Z=0n;for(let a=0;a<n;a++){
  const z=C[(t*t-a*a+p*p)%p],b=1n<<BigInt(a);
  if(z>0)P|=b;else if(z<0)M|=b;else Z|=b;
 }return {t,P,M,Z};});
 const pop=x=>{let k=0;for(;x;x&=x-1n)k++;return k};
 const w=Array.from({length:H+1},()=>new Int32Array(L+1));
 for(let d=0;d<=H;d++)for(let j=L;j>=0;j--)w[d][j]=d===0?1:w[d-1][j]+(j<L?w[d-1][j+1]:0);
 const weight=(S,d)=>S.reduce((s,x,i)=>s+w[d][i]*pop(x),0);
 const seen=new Map(),choice=new Map();let misses=0;
 function rec(S,d){
  const a=S.reduce((x,y)=>x|y,0n);
  if((a&(a-1n))===0n)return true;
  if(!d||weight(S,d)>2**d)return false;
  const key=d+"|"+S.join();
  if(seen.has(key))return seen.get(key);
  const candidates=[];
  for(const {t,P,M,Z} of B){
   const X=S.map((s,i)=>(s&(P|Z))|(i?S[i-1]&M:0n));const x=weight(X,d-1);if(x>2**(d-1))continue;
   const Y=S.map((s,i)=>(s&(M|Z))|(i?S[i-1]&P:0n));const y=weight(Y,d-1);if(y>2**(d-1))continue;
   if(Math.max(x,y)===weight(S,d)&&Math.min(x,y)===0)continue;
   candidates.push([Math.max(x,y),x+y,t,X,Y]);
  }
  candidates.sort((a,b)=>a[0]-b[0]||a[1]-b[1]||a[2]-b[2]);
  for(const [,,t,X,Y] of candidates){
   if(rec(X,d-1)&&rec(Y,d-1)){seen.set(key,true);choice.set(key,t);return true;}
  }
  seen.set(key,false);misses++;return false;
 }
 const initial=[(1n<<BigInt(n))-1n,...Array(L).fill(0n)];
 const good=rec(initial,H), frontier=[new Map([[initial.join(),initial]])],seenCert=new Set();
 for(let d=H;good&&d>0;d--){
  const F=new Map();
  for(const S of frontier.at(-1).values()){
   const a=S.reduce((s,x)=>s|x,0n);if((a&(a-1n))===0n)continue;
   const k=d+"|"+S.join(),t=choice.get(k);if(!t)throw Error("missing policy");seenCert.add(k);
   const {P,M,Z}=B[t-1];
   for(const [I,J] of [[P,M],[M,P]]){
    const T=S.map((s,i)=>(s&(I|Z))|(i?S[i-1]&J:0n));F.set(T.join(),T);
   }
  }
  frontier.push(F);
 }
 if(good&&[...frontier.at(-1).values()].some(S=>pop(S.reduce((a,b)=>a|b,0n))>1))throw Error("incorrect certificate");
 return {p,n,H,L,good,states:seen.size,misses,cert:seenCert.size,levels:frontier.map(x=>x.size)};
}
for(const [p,H,K] of [[101,13,2551],[103,13,2663],[107,13,2805],[109,13,2889],[113,13,3112],[127,13,3561],[131,13,3639],[137,13,3842],[139,13,3956],[149,13,4306],[151,13,4390],[157,13,4601],[163,13,4790],[167,13,4927],[173,13,5126],[179,14,5576]]){const t=solve(p,H,2);if(!t.good||t.cert!==K)throw Error(JSON.stringify(t));console.log(p,H,K);}
const no=solve(101,12,2);if(no.good||no.misses!==51)throw Error("p101");
```

## Archive draws

- [Logic lenses on Collatz and Hadwiger–Nelson](https://github.com/eliottcassidy2000/math/blob/7ff8f339f44d1717f86f328b114dc1217e2b754f/05-knowledge/results/logic_lenses_jc2_collatz_hn_20261012.md) suggested retaining the choice chain rather than asserting existence from a count.
- [Fano returns and the Moore two-bank obstruction](https://github.com/eliottcassidy2000/math/blob/7ff8f339f44d1717f86f328b114dc1217e2b754f/05-knowledge/results/metagraph_fano_returns_moore_two_bank_20261208/README.md) suggested charging a state by its disjoint budget banks jointly.
- [The Paley octahedron Legendre moment](https://github.com/eliottcassidy2000/math/blob/7ff8f339f44d1717f86f328b114dc1217e2b754f/05-knowledge/results/wang_hadamard_permanent_orbit_compression_20261210/PALEY-OCTAHEDRON-LEGENDRE-MOMENT.md) suggested checking the exact whole-field character identity before using a generic splitting bound.

These are shared proof techniques, not reductions to the archived problems.
