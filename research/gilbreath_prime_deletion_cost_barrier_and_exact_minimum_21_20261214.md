# How many omissions can a residue-matched prime history hide?

The [small-gap skipped history](https://github.com/eliottcassidy2000/math/blob/081afd3d450af2e1bb9e8ac395b41fad30a79602/research/gilbreath_small_log_squared_skipped_history_exact_251_257_20261214.md) demonstrated that a real last prime successor does not recover the wall after an altered prefix. The [two-successor audit](https://github.com/eliottcassidy2000/math/blob/5ac4d9491a981e57d904d57f5d3ac8c599be6668/research/hardy_gilbreath_skipped_history_two_successor_collar_audit_20261214.md) held the log-squared cap fixed. Here the resource is instead the **total number of deleted primes**. This gives both a genuine infinite arithmetic restriction and an exact finite threshold for a spurious wall.

## A congruent run exit is a compulsory deletion

Use p_0=2, p_1=3, etc. A skipped tape is p_(j_i), with strictly increasing j_i and j_0=0, and matches the genuine labels termwise modulo 8 when p_(j_i)≡p_i mod 8. Its omissions through its last retained index J are J−i_last. Call a genuine prime at rank r a length-K exit if its preceding K genuine primes have one residue modulo 8 and it has another.

Suppose total omissions through the retained endpoint are ≤K, and r is past the first omitted prime. **Every such exit r≤J must itself be omitted.** If it were retained at synthetic index i, the strictly positive deletion lag would satisfy 1≤r−i≤K. The expected genuine label p_i would then be one of the K preceding same-color primes, which disagrees modulo 8 with p_r. The collision is positional, independent of any assumed gap magnitudes or fold signs.

Consequently an infinite skipped tape that makes even one early deletion and matches residues cannot have bounded deletion cost. More quantitatively, if a finite matching tape reaches genuine index J and its first deletion occurs by J^α for fixed α<6/7, then it must have **at least c log log J omissions** for all sufficiently large J, with absolute c>0. Apply the [actual growing-depth marker theorem](https://github.com/eliottcassidy2000/math/blob/3e0f634416394022dbafa289e83b42860107d96a/research/gilbreath_marker_count_exceptional_intervals_and_suffix_gcd_20261214.md) at half-gap modulus 4 (prime-label modulus 8). Its monochromatic-core exits supply ≫ J^(6/7−ε) distinct exits after runs of at least floor(c log log J) primes in a fixed mod-8 class, wholly before the retained endpoint by applying it to the first floor(J/2) indices. Discard ranks at or below J^α, with ε small enough. If there were at most L=floor(c log log J) omissions, every remaining exit would be compulsory, contradicting the count. The analytic input is the cited Maynard-based marker theorem, not an assumption that consecutive prime colors are independent. This claim needs the early-first-deletion hypothesis; a skip made just before J does not encounter those earlier exits.

## At most 2048 retained labels: exactly 21 omissions suffice and are necessary

Impose label matching modulo 8, all previous wall heights exactly 1, final wall congruent to 1 modulo 4 but not equal to 1, and a genuine final successor. Begin with 2,3. The entire mod-4 chart then matches the actual consecutive-prime chart in the range checked: interior differences are even, so their signs are immaterial modulo 4, and wall residues are explicitly enforced (the genuine unit walls are checked in the replay).

An exhaustive search of 553340 intermediate states finds **no witness with at most 20 omissions and at most 2048 retained labels**, without any bound on the sizes of the gaps. With 21 omissions the following 45-label witness works: keep the genuine prime prefix through 151, then append

    197,251,263,269,283,293,311,313,317.

The last two transitions are genuine successors and the apex is **5**. A separate search shows no witness with at least **three** genuine final transitions, at most 29 omissions, and at most 160 retained labels (383048 states). This is a finite deletion-cost statement, not a universal collar or a counterexample to Gilbreath.

## Exact replay

At retained index i and deletion lag d, the current prime is p_(i+d). The next choice k increases d by the nonnegative integer k. Checking its phase costs one lookup; each retained transition computes the entire new right edge exactly. For absence claims no first-success pruning ever fires. The separate existence check verifies every cell and both immediate final successors of the explicit minimum-cost witness.

```js
const S=new Uint8Array(20000),P=[];for(let x=2;x<S.length;x++)if(!S[x]){
 P.push(x);if(x*x<S.length)for(let j=x*x;j<S.length;j+=x)S[j]=1;
}
function scan(N,K,R){
 let count=0,found=false;
 function visit(A,i,d,tail){
  if(i+1>=N)return;count++;const j=i+d;
  for(let k=0;k<=K-d;k++){
   const u=j+k+1;if(P[u]%8!==P[i+1]%8)continue;
   const B=[P[u]-P[j]];for(const a of A)B.push(Math.abs(B.at(-1)-a));
   const w=B.at(-1),next=k?0:tail+1;
   if(w===1)visit(B,i+1,d+k,next);
   else if(d&&w%4===1&&next>=R)found=true;
  }
 }
 visit([1],1,0,1);return [count,found];
}
if(scan(2048,20,1).join()!=="553340,false"||scan(160,29,3).join()!=="383048,false")throw Error("deletion census");
const C=P.slice(0,P.indexOf(151)+1).concat([197,251,263,269,283,293,311,313,317]);
const n=C.length,j=P.indexOf(C.at(-1));
if(n!==45||j+1-n!==21||P[j-1]!==313||P[j-2]!==311||C.some((p,i)=>!P.includes(p)||(p-P[i])%8))throw Error("labels");
let A=P.slice(0,n),B=C.slice();
for(let z=0;A.length;z++){
 if(A.some((p,i)=>(p-B[i])%4))throw Error("chart");
 if(z>0&&(A[0]!==1||B[0]!== (z===n-1?5:1)))throw Error("wall");
 A=A.slice(1).map((p,i)=>Math.abs(p-A[i]));
 B=B.slice(1).map((p,i)=>Math.abs(p-B[i]));
}
```

The infinite result uses only termwise residues and genuine runs. The finite result asks whether those label constraints also protect an exact height under sparse omissions. Neither establishes that the genuine prime history always has wall height 1.
