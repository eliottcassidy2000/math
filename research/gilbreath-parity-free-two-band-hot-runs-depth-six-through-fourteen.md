# Removing output parity from two-band sixth-difference prime-run bounds

Let consecutive primes greater than 5 have half-gaps in {B,B+1,B+2,B+H,B+H+1,B+H+2}, with integer B≥1. A sixth absolute difference of these half-gaps is hot when it exceeds 10. No output parity restriction is assumed.

* H=9: no two adjacent hot cells.
* H=10,11,12: every hot run has length O(log(2+B)).
* H=13: the same logarithmic bound holds except for B=0,45,90 mod 105. Those three classes have upper bounds with log exponents 3,4,3, respectively.
* H=14: the logarithmic bound holds except for B=22,44,45,67,97 mod 105. Those five classes satisfy O(log²(2+B)). The modulus-15 scalar drift fails in four classes; adding 7 removes every such obstruction and gives singletons in all four.

The earlier [single-class result](https://github.com/eliottcassidy2000/math/blob/1425f6b4a1313ed48be0cc0d0cdc7334dbeda169/research/gilbreath-depth-six-two-band-hot-runs-force-prime-progressions.md) required one mod-4 output class. This uses the prime wheel rather than strengthening that assumption. H=12 is nonvacuous: the consecutive primes 75979,75983,75989,75991,75997,76001,76003,76031 have half-gaps (2,3,1,3,2,1,14), and sixth difference 11 for B=1. No transfer is known that makes a failure at the leading prime-2 boundary obey this band restriction.

## Graph and certificate

The alphabet labels a half-gap by its upper-band bit a and its offset b∈{0,1,2}; its full gap is 2(B+Ha+b). Enumerate all 6^7 literal seven-gap words. The ordinary difference kills the common B at its first step, so hotness is independent of B, and the five word counts from H=9 to H=13 are 64,544,3236,11532,29340. A state in the graph retains the first six letters and the residue of the first prime modulo 15 or 105. A seven-letter word gives an edge to the shifted six-letter state only if its eight prime addresses are units at the wheel; update the residue by its first full gap. All genuine windows away from prime 7 survive the modulus-105 graph. At most eight windows can touch prime 7, so excluding them has an absolute cost independent of run length.

For H=9 at wheel 15 the graph is acyclic and every vertex path has at most two vertices. In the other cases a walk visits only a bounded number of strongly connected components, and the total transient contribution is bounded by the finite graph size. For a cyclic component, assign each vertex a path from a root and its vector (length, count of upper-band letters, sum of offsets). For every edge compare the newly accumulated path vector with the one retained at its destination. The discrepancy vectors have constant weighted drift precisely if their H-weighted second and third coordinates divided by their first coordinate agree by cross multiplication (including zero first coordinate). The first-coordinate gcd is the graph period. This makes weight a scalar multiple of time plus a bounded vertex potential. Paths need not repeat the same cycle.

## From bounded phase palettes to prime-run bounds

In one component choose a phase whose vertices exhibit the fewest distinct potential values. If their number is k and the period is P, sample the prime at this phase every P edges. The possible sample locations form k translates of the same arithmetic progression: c+jS+e with k named integer intercept offsets e. Here S is integral since each closed walk has an integral total full-gap weight and P is the gcd of all closed-walk lengths, and S is positive and O(B+1) because each individual full gap is O(B+1). Similarly, comparing any two timed root paths in the same phase gives an integer relative intercept. Take k distinct primes not dividing S and use one per intercept; CRT gives an index progression on which every option is divisible by its assigned prime. At most k of those indices can be valid because a positive prime multiple of the guard must equal that guard, and each such equality can occur only once along its strictly increasing option. The first k eligible guards are O_k(log(2+S)) by the prime number theorem applied to the primorial, so the product and the resulting run bound are O_k(log^k(2+B)). See the [rational-drift phase transfer](https://github.com/eliottcassidy2000/math/blob/29b3e2a1d3dcf8d278ca4f14111faf4948a00700/research/gilbreath-rational-drift-odd-prime-phase-compression.md) for the underlying single-phase construction. The graph makes this a proof about *actual consecutivity*, not primes chosen from a common residue without regard to intervening gaps.

## Reproducibility

A direct Tarjan graph replay is below. At wheel 15, the cyclic component counts at H=9,…,13 are 0,16,34,90,224. At H=10–12 every component has a singleton phase. At H=13, only B≡0 mod 15 needs lifting, and at wheel 105 those seven classes have counts 254,20,4,2 with best-phase size 1,2,3,4, respectively. The non-singleton counts for B=0,45,90 are respectively 1,24,1; taking the largest palette size in each gives the stated exponents.
At H=14, there are 54,260 literal hot words. At wheel 15, B=3,6,8,11 have unequal drift in 4,2,2,4 components respectively. Lifting these four classes to wheel 105 verifies 262 cyclic components, all with equal drift and a singleton phase. The other nonsingleton phase cases at wheel 15 are B=0,5,7,9,14; their wheel-105 lift gives 734 singleton components and 40 of palette size two. Those 40 are distributed 1,18,18,1,2 over B=22,44,45,67,97. The six wheel-15 base classes not listed above already have scalar drift and singleton phases, so no lift is needed for them. There are now no unequal-drift exceptions at H=14.

```js
function bank(H,d=6,T=10){
 const L=6**d, words=[];
 for(let j=0;j<6*L;j++){
  let q=j,t=new Uint8Array(d+1),a=new Uint16Array(d+1);
  for(let i=d;i>=0;i--){t[i]=q%6;q=(q/6)|0;a[i]=t[i]%3+(t[i]>=3?H:0);}
  for(let r=d;r>0;r--)for(let i=0;i<r;i++)a[i]=Math.abs(a[i+1]-a[i]);
  if(a[0]>T)words.push([Math.floor(j/6),j%L,t,a[0]]);
 }
 return words;
}
function check(H,P,bs){
 const L=6**6,V=L*P,words=bank(H);
 const counts={},badB=[],notAPB=[];let maxC=0,maxA=0,maxphase=0,maxcycperiod=0,minmin=10,maxsize=0;
 const ok=Array(P).fill(0).map((_,i)=>i%3&&i%5&&(P===15||i%7));
 const units=ok.map((v,i)=>v?i:-1).filter(i=>i>=0);
 for(const B of bs){
  let st=Array.from({length:6},(_,i)=>2*(B+(i>=3?H:0)+i%3)%P);
  const E=new Map();
  for(const [a,b,t] of words){
   let sums=[0];for(const i of t)sums.push((sums.at(-1)+st[i])%P);
   for(const q of units)if(sums.every(s=>ok[(q+s)%P])){
    const u=a*P+q,v=b*P+(q+sums[1])%P;
    if(!E.has(u))E.set(u,[]);
    if(!E.has(v))E.set(v,[]);
    E.get(u).push(v);
   }
  }
  let idx=0,stack=[],I=new Map(),J=new Map(),ids=new Map(),C=[];
  function dfs(u){
    I.set(u,++idx);let j=idx;stack.push(u);
    for(const v of E.get(u)){if(!I.has(v)){dfs(v);j=Math.min(j,J.get(v));} else if(!ids.has(v))j=Math.min(j,I.get(v));}
    J.set(u,j);
    if(j===I.get(u)){let v,S=[];do{v=stack.pop();S.push(v);ids.set(v,C.length);}while(v!==u);C.push(S);}
  }
  for(const u of E.keys())if(!I.has(u))dfs(u);
  const ca=[],cc=[];let bbad=0,bnap=0;
  const gcd=(a,b)=>b===0?a:gcd(b,a%b);
  for(let i=0;i<C.length;i++){
    const S=C[i],cycle=S.length>1||E.get(S[0]).includes(S[0]);
    let aa=0,c=0;
    for(const u of S)for(const v of E.get(u)){const k=ids.get(v);if(k!==i){aa=Math.max(aa,ca[k]);c=Math.max(c,cc[k]);}}
    ca.push(aa+!cycle);cc.push(c+cycle);maxA=Math.max(maxA,ca[i]);maxC=Math.max(maxC,cc[i]);
    if(!cycle)continue;
    maxsize=Math.max(maxsize,S.length);
    let A=new Map([[S[0],[0,0,0]]]),Q=[S[0]],D=[];
    for(let k=0;k<Q.length;k++){
      const u=Q[k],l=Math.floor(u/(P*6**5)),[t,a,b]=A.get(u),w=[t+1,a+(l>=3?1:0),b+l%3];
      for(const v of E.get(u))if(ids.get(v)===i){if(!A.has(v)){A.set(v,w);Q.push(v);}else D.push(w.map((n,j)=>n-A.get(v)[j]));}
    }
    const r=D.find(d=>d[0]),p=D.reduce((g,d)=>gcd(g,Math.abs(d[0])),0);maxcycperiod=Math.max(maxcycperiod,p);
    if(D.some(([t,a,b])=>(a*H+b)*r[0]!==t*(r[1]*H+r[2]))){bbad++;continue;}
    const L=Array.from({length:p},()=>new Set());
    for(const [t,a,b] of A.values())L[t%p].add((a*H+b)*r[0]-t*(r[1]*H+r[2]));
    const m=Math.min(...L.map(s=>s.size));counts[m]=(counts[m]??0)+1;if(m>1)bnap++;
  }
  if(bbad)badB.push([B,bbad]);if(bnap)notAPB.push([B,bnap]);
 }
 return {H,P,w:words.length,counts,badB,notAPB,maxC,maxA,maxcycperiod,maxsize};
}
const range=n=>Array.from({length:n},(_,i)=>i);
for(let h=9;h<=14;h++)console.log(check(h,15,range(15)));
console.log(check(13,105,range(105).filter(b=>b%15===0)));
for(const b of [0,45,90])console.log(check(13,105,[b]));
console.log(check(14,105,range(105).filter(b=>[3,6,8,11].includes(b%15))));
console.log(check(14,105,range(105).filter(b=>[0,5,7,9,14].includes(b%15))));
```

For Node, a larger recursion stack may be needed for Tarjan's recursion. This is a finite certificate for the stated band alphabet, not an assertion about arbitrary prime gaps.
