# A single zero-apex anchor defeats adaptive cuts

[Hadamard's every-cut zero-test construction](https://github.com/eliottcassidy2000/math/blob/6edeeb35c45d610f3557a3d0395f2e41852d7443/research/hadamard-gilbreath-every-cut-zero-versus-nonzero-dickson.md) can choose a different zero tape for each cut. That suffices for fixed banks. An adaptive protocol may choose a different bank on each zero tape, so the quantifier order matters. Here we give a common-zero construction through eleven gaps and actual-prime adaptive minimax certificates at three and four gaps.

## Unconditional actual-prime budgets at three and four gaps

The target is the bit “is the final interior apex zero?” Ordered prime residues mod 12 are trusted; the total span is optionally also trusted. Queries are adaptive clean exact interval sums. The optimal worst-case counts are:

| half-gaps | no free span | trusted total span |
|--:|--:|--:|
|3|3|2|
|4|4|3|

For each cell the finite same-trusted-data panel in the replay defeats every deterministic decision tree one read below the bound. The recursion tests every possible next physical interval and requires every answer branch to be solvable. Constant queries cannot help and can be omitted. Independent trial division produces the consecutive-prime tapes before minimax. A spanning tree after the appropriate contraction attains the bound for all prime tapes, so the panel's lower bound is also the exact unrestricted-in-height prime budget. These panels give no unconditional adaptive claim at five or more gaps.

## Common-zero sign certificate

Let L≥4, let x=(x₀,…,x_L) be a nonzero binary cut indicator with x₀=0, and let D denote forward differences. Choose w_i∈{±C(L−2,i)} for 0≤i≤L−2 so that

    Σ_i w_i (D²x)_i ≠ 0  for every nonzero x with x₀=0.

Equivalently the coefficient vector a=D²-transpose w has no nonempty zero-sum subset after removing a₀. The signed vectors in the replay pass this condition for each L=4,…,11 (4,072 cuts altogether). This is a finite sign certificate, no all-L existence claim.

Fix positive gaps g_i by demanding
`g_(i+1) − g_i = σ_i A (i+1)^(L−3)`, where
`σ_i = (−1)^(L−2−i) sign(w_i)`, A is a sufficiently large positive integer, and g₀ is large enough. The first absolute difference row is the strictly increasing polynomial row A(i+1)^(L−3). Each forward-difference row through order L−3 has positive entries, and the last difference of that row vanishes, giving apex zero. For any cut x, perturb the gaps by Dx. The first signs remain σ_i and all intermediate difference signs remain positive for sufficiently large A (only finitely many cuts and entries). Therefore the perturbed apex is exactly `|Σ_i w_i (D²x)_i|`, strictly positive. The *same* g works for every cut. Since the prefix heights changed by x, the per-cut disagreement support is still exactly the crossing intervals.

## Conditional actual primes from one packet, and adaptive consequence

Multiply all prefix offsets in all 2^L tapes by a common large integer Q divisible by the prescribed residue modulus and by every prime up to the total number of selected positions. Place the tapes at fixed, disjoint translations that are multiples of Q. The union is prime-tuple admissible: at primes up to its cardinality all offsets occupy just one residue, and larger primes cannot exhaust their residue fields. Assign each unselected position inside each tape window its own fresh prime larger than the entire packet's width and coprime to Q. Choose the common start to be 1 mod Q and to make each unused position divisible by its assigned prime. CRT gives a progression, on which all selected linear forms are admissible. Under Dickson's conjecture they are simultaneously prime infinitely often, and all unselected positions are then composite. This realizes the common zero tape and all opposing positive windows with the same ordered residues, in one conditional family. Exact interval differences are preserved up to the common positive scale Q. Q may be enlarged for any prescribed finite residue modulus.

For an arbitrary fixed trusted interval graph with k components, answer every clean adaptive query using that one zero tape. If the paid graph on the quotient remains disconnected, its cut into components is one of the witnesses in the packet. It gives a positive tape with identical trusted data and identical answers along the *entire path* the algorithm followed. Hence no clean protocol terminates before the paid graph is connected. The optimum is k−1 (tree decoding attains it), unconditionally for unrestricted positive tapes through length eleven and, under Dickson, for actual prime windows through length eleven. Along the all-honest zero path a one-sided variant with t possible lies and no erasures likewise forces every cut to meet more than t paid queries: otherwise the positive tape can follow the same path by lying on precisely the crossing queries. This is only a lower bound for lies, not an exact adaptive fault budget.

## Reproduction
```js
const panels=[{"n":3,"trust":true,"minDepth":1,"starts":[2345443,2472823,2476039,2478067]},{"n":3,"trust":false,"minDepth":2,"starts":[2079463,2169859,2181871,2333323,2372191,2380303,2445259,2454871,2464963,2471347,2485831,2498131]},{"n":4,"trust":true,"minDepth":2,"starts":[1760113,1892353,2003857,2078161,2086081,2097229,2144893,2166961,2217217,2221069,2275333]},{"n":4,"trust":false,"minDepth":3,"starts":[390647,700103,761051,1078739,1182347,1268843,1287899,1368491,1429319,1448003,1974983,1982627,2026487,2044151,2132771,2136587,2154743,2200943,2222327,2227451,2409431,2476511,2495807]}];
const forms=[[4,[1,-4,6,-4,1]],[5,[1,-5,10,-8,1,1]],[6,[1,2,-13,20,-13,2,1]],[7,[1,3,-19,35,-25,1,3,1]],[8,[1,4,4,-44,70,-44,4,4,1]],[9,[1,5,-34,14,84,-126,84,-34,5,1]],[10,[1,6,13,8,-154,252,-154,8,13,6,1]],[11,[1,7,19,21,-258,462,-294,-6,21,19,7,1]]];
function gcdTest(n){for(let p=2;p*p<=n;p++)if(n%p===0)return false;return n>=2;}
function tape(x,n){let A=[];for(let v=x;A.length<=n;v++)if(gcdTest(v))A.push(v);if(A[0]!==x)throw Error('start');let row=A.slice(1).map((v,i)=>(v-A[i])/2);while(row.length>1)row=row.slice(1).map((v,i)=>Math.abs(v-row[i]));return {A,z:row[0]===0};}
for(const {n,trust,minDepth,starts} of panels){
 const T=starts.map(x=>tape(x,n)),a=T[0].A,E=[];
 if(T.some(x=>x.A.some((v,i)=>(v-a[i])%12)||(trust&&x.A[n]-x.A[0]!==a[n]-a[0])))throw Error('trusted data');
 for(let u=0;u<n;u++)for(let v=u+1;v<=n;v++)if(!trust||u||v!==n)E.push([u,v]);
 function works(S,d){
  if(S.every(x=>x.z===S[0].z))return true;if(!d)return false;
  for(const [u,v] of E){const M=new Map;for(const x of S){const k=x.A[v]-x.A[u];if(!M.has(k))M.set(k,[]);M.get(k).push(x);}
    if(M.size>1&&[...M.values()].every(Y=>works(Y,d-1)))return true;}
  return false;
 }
 if(works(T,minDepth)||!works(T,minDepth+1))throw Error('adaptive depth '+n+' '+trust);
}
function choose(n,k){let a=1;for(let j=1;j<=k;j++)a=a*(n-j+1)/j;return a;}
for(const [n,a] of forms){
 let w=[];for(let i=0;i<n-1;i++){w[i]=a[i]+2*(w[i-1]||0)-(w[i-2]||0);if(Math.abs(w[i])!==choose(n-2,i))throw Error('weights');}
 if(a[n-1]!==-2*w[n-2]+w[n-3]||a[n]!==w[n-2])throw Error('tail');
 let q=[0];for(const v of a.slice(1))q=q.concat(q.map(x=>x+v));if(q.slice(1).includes(0))throw Error('cut');
}
console.log({panels:panels.length,tested:forms.reduce((g,[n])=>g+(1<<n)-1,0)});
```

## Three archive transfers

- [Guarded Fibonacci tape compiler](https://github.com/eliottcassidy2000/math/commit/fff9930459e1c9ab223e63611e0635954f6c2209): preserve one source tape while varying its guarded successor, rather than letting each witness pick a different source.
- [Two-sheet signed mass](https://github.com/eliottcassidy2000/math/blob/965d37bb734f2472487d073f35611043c7065b37/research/mixed_prime_two_sheet_first_fraction_all_pairs_20261214.md): retain the signed form before the coarse norm. Here cancellation of a signed binomial sum is the exact failure criterion for the common anchor.
- [Near-full circular two-parity decoder](https://github.com/eliottcassidy2000/math/commit/c8671a73602bc831fd0cd85e574eddb90aa964a7): quotient connectivity prices named interval reads. In the adaptive problem it must hold on the same transcript, not only after replacing the underlying input.

Interior observer result, not the leading-prime-2 conjecture.
