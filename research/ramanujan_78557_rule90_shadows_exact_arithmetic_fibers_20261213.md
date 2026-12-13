# Exactly which arithmetic seeds masquerade as 78,557 under Rule 90?

Use the [covered-address versus cellular-clock card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/sierpinski-78557-covered-address-versus-cellular-clock.md), the [phase-address/CRT bank-minimality calculation](https://github.com/eliottcassidy2000/math/commit/30fbd7d1a59a99c29a047ff63df071bff0a5231f), and [Erdős's arithmetic shadow](petersen_physical_cycles_pollock_ternary_and_rule90_loss_20261213.md). Use that last note's exact two-channel seed: XOR the 3,5,13 hit masks in channel one and the 7,19,37,73 hit masks in channel two. The ignored 109 mask is not part of the observer. For each prime, the hit mask is one exponent residue modulo its doubling order, or empty.

**Result.** Among odd multipliers modulo 140,100,870 (twice the product of the seven primes), only one seed has the same two-channel initial state as 78,557. There are exactly 12 seeds with the same state after one step and 30 after two or any later step. Only 78,557's class covers in the seven-prime bank. The smallest distinct odd lookalikes are 13,690,857 after one step and 4,350,799 after two. They are not merely missing a divisor in this bank: their terms at exponents 10 and 22, respectively, are the primes 14,019,437,569 and 18,248,573,648,897 (exact trial division). This neither asserts nor tests minimality of the known multiplier outside this observation fiber.

## Why the second channel really has two readings

Write D_p for the XOR difference of two hit masks of p, and T for the one-cell shift. The kernels of one Rule 90 step and of two steps are the period-two and period-four masks, respectively. All later steps have the same kernel as step two. These follow from the four-rail projection in the [earlier cover note](ramanujan_sierpinski_78557_signed_gate_rule90_ternary_register_20261213.md).

For matching the second channel at time two, the sum of D_7,D_19,D_37,D_73 must have period four. Apply 1+T^18. All but D_37 vanish on the left; the result at right has period two. The left support has at most four sites, so it vanishes. Hence the 37-phase is unchanged or shifted by 18, the latter giving a one-site difference per 18-block at residue 9. Now the entire difference has period 18 as well as period 4, hence period 2. Applying 1+T^9 leaves only the changes from D_19 and D_37, with support at most twelve (on 36 sites) so it cannot equal the nonzero constant vector. Thus the combined 18-block difference of 19 and 37 is period nine.

If 37 moved, its one-site contribution in the 18-block forces 19 to disappear (odd support required). But residues 9 and 15 do not pair modulo nine. So 37 is fixed. The 19 phase must either stay 15 mod 18 or shift to 6 mod 18, contributing the single 9-residue 6 in the latter case. In the resulting 9-block, the full difference is constant (period two and nine). If zero, 7 cannot change: dropping it toggles the three residues 1 mod 3, while moving it toggles six. The other two changes toggle at most three, and if they toggle three those include two residues 0 mod 3. Hence all phases are fixed. If the difference is one, 7 must move between two present classes (six toggles). The three other toggles must then be 0,3,6 because they include 3 and 6. There is exactly one such choice: 7 moves 1→2, 19 goes 15→6, and 73 goes 3→0. The resulting constant difference already dies at step one. This proves the two readings at both times.

## First channel, CRT, and the small optimal sidecar

The 13 mask difference has support at most six, so cannot be a nonzero period-four mask. It remains unchanged. The three 3-masks are all period two. For 5, matching at step one permits only phase 1 or phase 3 (their XOR has period two), and at step two permits all four phases and empty. Thus the two channels give 3·2·2=12 and 3·5·2=30 choices. All marked residues used in the high-order primes correspond to a unique multiplier residue. Only 3 and 5 may have empty hit masks, corresponding uniquely to multiplier residue zero at those primes. CRT realizes each phase vector in one odd class. Among the 29 non-covering classes at time two there are at least four uncovered addresses each, so even restoring the unused 109 mark, which covers at most one phase, cannot fix them.

The sharp fixed-width sidecar for **full arithmetic class recovery** is four bits after one step or five bits after two. At time two, encode the residue mod 15 plus one high-channel branch bit; the trivial lower bound is ceil(log2(30)). This is not a lower bound for recognizing only which class is a cover. Compared with the unrestricted two-channel eight-bit sidecar, four rail bits are possible per channel as vectors, but arithmetic hit masks realize only the finite CRT fiber above.

## Exact replay (independent phase enumeration)
```js
const D={3:2,5:4,7:3,13:12,19:18,37:36,73:9};
const mask=(1n<<36n)-1n;
const R=x=>(((x<<1n)&mask)|(x>>35n))^((x>>1n)|((x&1n)<<35n));
const H=(d,r)=>{let q=0n;if(r>=0)for(let i=r;i<36;i+=d)q|=1n<<BigInt(i);return q;};
const G=[[3,5,13],[7,19,37,73]], B=[[0,1,11],[1,15,27,3]];
function lifts(ps,rs){let x=1,M=2;for(let i=0;i<ps.length;i++){const p=ps[i],n=rs[i],r=n<0?0:Array.from({length:p},(_,k)=>k).find(k=>(k*2**n+1)%p===0);
 while(x%p!==r)x+=M;M*=p;}return x;}
function read(t){let O=x=>{for(let j=0;j<t;j++)x=R(x);return x;};return G.map((ps,j)=>{
const y=ps.reduce((a,p,i)=>a^O(H(D[p],B[j][i])),0n),rows=[];
function go(i,v,c){if(i===ps.length){if(c===y)rows.push(v);return}const m=D[ps[i]];for(let r=-1;r<m;r++)go(i+1,[...v,r],c^O(H(m,r)));}go(0,[],0n);return rows;});}
const prime=n=>{if(!Number.isSafeInteger(n)||n<2)return false;if(n%2===0)return n===2;for(let j=3;j*j<=n;j+=2)if(n%j===0)return false;return true;};
for(let t=0;t<=2;t++){
 const [a,b]=read(t),ps=G.flat();let all=a.flatMap(x=>b.map(y=>{let v=[...x,...y];return [lifts(ps,v),Array.from({length:36},(_,i)=>i).filter(i=>!ps.some((p,j)=>v[j]>=0&&i%D[p]===v[j]))];})).sort((a,b)=>a[0]-b[0]);
 let expect=[1,12,30][t],primeTerm=[null,14019437569,18248573648897][t], exponent=[null,10,22][t];
 if(all.length!==expect||all.filter(r=>!r[1].length).map(r=>r[0]).join()!=="78557")throw Error("fiber");
 if(t&&(!prime(primeTerm)||all[1][0]*2**exponent+1!==primeTerm||all.slice(1).some(r=>r[1].length<4)))throw Error("prime term");
 console.log({t,classes:all.length,leastDifferent:all[1]?.[0],exponent,primeTerm});
}
```
