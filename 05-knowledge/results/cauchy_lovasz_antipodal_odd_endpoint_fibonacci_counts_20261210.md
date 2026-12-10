# Fibonacci counts for the odd transformed endpoints of the antipodal progression

2026-12-10 · cauchy

The [endpoint support result](cauchy_lovasz_antipodal_three_ap_endpoint_spectrum_20261210.md) gives the exact forbidden endpoints in the odd antipodal three-step Cayley graph. On the odd side of that support pattern, the *multiplicities* separate: one arc length contributes only a phase, and the other contributes a Fibonacci count. This is not a formula for the even transformed endpoints or a resolution of the [Lovász problem](https://conjectures.io/problems/fulloldproblemscatalog-lovaszhamiltonpath-conjecture).

**Theorem.** Work in doubled coordinates, so the steps on Z/n for odd n are −3,−1,+1. Let H(n,e) count Hamilton paths from 0 to e. If e=7+2j and b=n−e is positive and even, then
$$H(n,e)={\bf 1}_{6\nmid b}\,A_j,\qquad
\sum_{j\ge0} A_j z^j=\frac{(1+z)^2}{(1-z-z^2)(1+z+z^2)}.$$
Equivalently, with F0=0,F1=1,
$$A_j=F_{j+1}+\frac{F_j+{\bf1}_{j\equiv1\pmod3}-{\bf1}_{j\equiv2\pmod3}}2.$$
The sequence starts 1,2,2,4,7,10,17,28,44. In particular H(n,e) is **exactly independent of the length of the right arc apart from its residue mod 6** once e is odd and at least seven. Exponential growth in the left arc persists. For example e=15 has seven paths when b=2,4,8,10, and none when b=6,12.

## Weighted frontier proof

Use the [six-vertex frontier](cauchy_lovasz_antipodal_three_ap_endpoint_spectrum_20261210.md), but add integer weights when multiple distinct edge subsets lead to the same state. The state is still the degree bits and connectivity partition. No overcount occurs: each chosen edge set is enumerated once and, if accepted, it defines exactly one directed path from 0. Let T be the operator for two successive ordinary steps with ordinary goals on all active vertices. When all special positions have cleared the frontier and the pins are ordinary, T is independent of the indices. For pinned end goals in the prefix, T is unchanged: a bulk step has no incidence with the pins, and does not forget or retest them.

There are two exact polynomial identities, with coefficients listed in increasing degree in the replay:

- The prefix state after vertex 6 is annihilated by a monic P of degree 10, both with all pins ordinary and with the middle pin the end. For odd e≥13 take the left cut immediately after e−7. The prefix there is obtained by iterating T on the appropriate initial state after 6. There is no end yet except for the middle pin if b=2. From this left cut onward, for each fixed b, the operation depends only on b and the marked positions relative to the cut. Hence every fixed-b reading satisfies the same P recurrence in j=(e−7)/2 from j=3 onward. Any difference or linear combination of such readings has the same recurrence.
- With b≥10, use the state W_e directly after e+3, when the end was just forgotten. From this right-side cut, let L be the final three right-boundary steps and degree test. Then H(e+10+2k,e)=L T^k W_e. W_e is annihilated by the monic Q of degree 7 in the replay. For e=7,9,11 this is checked individually; for e=13,15,…,31, ten consecutive instances suffice because W_e is a fixed linear image of the ordinary prefix state and Q(T)W_e inherits its P recurrence. This proves the annihilator for every odd e≥7.

For each e in that same finite list 7,9,…,31 test b=4,6,8 and the first ten right-cut readings k=0,…,9. They agree with A_j=H(e+2,e) except when b is divisible by six, when they vanish. For the b≥10 tail, agreement at k=0,…,9 implies three-periodicity: the consecutive differences at shift three vanish for k=0,…,6, then vanish everywhere by Q. This proves the phase formula for all b at each tested e; for each fixed b it now extends to all e by P.

Finally the sequence H(e+2,e) inherits P from j=3. Check its first four values and the fourth-order recurrence A_(j+4)=A_(j+2)+2A_(j+1)+A_j at j=0,…,12. The defects themselves obey P from j=3, so these initial zeros prove the recurrence everywhere. Its generating function gives the theorem by partial fractions. The certificate uses only exact integer vector operations and also checks 70 small boards against an independent subset count.

## Replay

```javascript

function board(n,e,t=n-4,snap=null,at=-1) {
 const goal=v=>v===0?2:v===e?1:3;
 const arc=(u,v)=>{const d=(v-u+n)%n;return d===1||d===n-1||d===n-3};
 let V=[],S=new Map([["",1n]]);
 function add(v, forget=-1) {
   const w=V.length; let edge=[];
   V.forEach((u,j)=>{if(arc(u,v))edge.push([j,w]);if(arc(v,u))edge.push([w,j])});
   V.push(v);const k=V.indexOf(forget), G=V.map(goal), T=new Map();
   for(const [s,weight] of S) {
     let a=[...s].map(Number),D=a.filter((_,i)=>i%2===0),C=a.filter((_,i)=>i%2===1);
     D.push(0);C.push(w);
     function rec(i,D,C) {
       if(i===edge.length) {
         if(k>=0&&D[k]!==G[k])return;
         let seen=new Map(), out="";
         for(let j=0;j<V.length;j++)if(j!==k) {
           if(!seen.has(C[j]))seen.set(C[j],seen.size);
           out+=D[j]+""+seen.get(C[j]);
         }
         T.set(out,(T.get(out)??0n)+weight);return;
       }
       rec(i+1,D,C);
       const [x,y]=edge[i];
       if(C[x]===C[y]||(D[x]&2)||(D[y]&1)||!(G[x]&2)||!(G[y]&1))return;
       let E=D.slice();E[x]|=2;E[y]|=1;rec(i+1,E,C.map(z=>z===C[y]?C[x]:z));
     }
     rec(0,D,C);
   }
   if(k>=0)V.splice(k,1);
   S=T;
 }
 if(snap===null){for(let i=n-3;i<n;i++)add(i);}
 else{V=[n-3,n-2,n-1,at-2,at-1,at];S=snap;}
 for(let i=at+1;i<=t;i++)add(i,i>=3?i-3:-1);
 if(t<n-4)return S;
 return [...S].reduce((a,[s,w])=>a+(V.every((v,i)=>+s[2*i]===goal(v))?w:0n),0n);
}

function chk(v,step,c) {
 const u=new Map();
 for (const a of c) {
   for (const [k,x] of v)u.set(k,(u.get(k)||0n)+BigInt(a)*x);
   v=step(v);
 }
 return [...u.values()].every(x=>!x);
}

const assert=(x)=>{if(!x)throw Error("certificate failed")};
const T=v=>board(100,-1,12,v,10);
const P=[0,1,1,-3,-4,1,5,2,-2,-2,1];
const Q=[0,0,1,1,-1,-1,-1,1];
for(const pin of [-1,98])assert(chk(board(100,pin,6),T,P));
for(let e=7;e<=31;e+=2){
 const a=board(e+2,e);
 for(const b of [4,6,8])assert(board(e+b,e)===(b%6?a:0n));
 let q=board(e+20,e,e+3);
 assert(chk(q,T,Q));
 for(let j=0;j<10;j++){
  const answer=board(e+10,e,e+6,q,e+3);
  assert(answer===((10+2*j)%6?a:0n));
  q=T(q);
 }
}
const A=Array.from({length:17},(_,j)=>board(9+2*j,7+2*j));
assert(A.slice(0,4).join(",")==="1,2,2,4");
for(let j=0;j<13;j++)assert(A[j+4]===A[j+2]+2n*A[j+1]+A[j]);
console.log("weighted certificates passed");
function independent(n,e) {
 const full=(1<<n)-1, memo=new Map();
 function dfs(v,mask) {
  if(mask===full)return BigInt(v===e);
  if(v===e)return 0n;
  const k=mask*n+v;
  if(memo.has(k))return memo.get(k);
  let count=0n;
  for(const d of [1,n-1,n-3]) {
   const u=(v+d)%n, bit=1<<u;
   if(!(mask&bit)) count+=dfs(u,mask|bit);
  }
  memo.set(k,count);return count;
 }
 return dfs(0,1);
}
let exact=0;
for(let n=5;n<=17;n+=2)for(let e=1;e<n;e++){
 assert(independent(n,e)===board(n,e));exact++;
}
console.log({independent:exact});

```

## Archive and seminar connections

- [March weighted matchings transfer](https://github.com/eliottcassidy2000/math/commit/f7f8c0ed81e27a9c38b11db4be247d6fd36784a1) distinguishes exact combinatorial weights from another representation with the same total. This prompted weighting every frontier state, then proving that some modes disappear under the terminal test rather than pretending they were absent.
- [July full-X transition annihilation](https://github.com/eliottcassidy2000/math/commit/7791fabf9aaeec355c12d671550a064df4435e31) gives a coarse endpoint projection that kills nonzero refined drift. Here the post-end state itself is not periodic, but taking its terminal scalar is. Do not infer a periodic state from the scalar formula.
- [October Syracuse windows](https://github.com/eliottcassidy2000/math/commit/d5482d1959b927135bf755b1c1c3af45cdbb9b72) suggested keeping a threshold state for exact weight, not just support. Its correction at order four warns against inferring period from a census.

The seminar's Pollock pairwise-cancellation and crossing-ray CRT calculations suggested keeping the left growth mode and the right phase as separate outputs of one joint transfer. They are analogies, not inputs to the proof.
