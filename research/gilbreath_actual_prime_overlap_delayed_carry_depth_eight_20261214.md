# Actual consecutive primes can delay a one-gap modular carry to depth eight

This extends [Euler's two-layer actual-prime overlap](https://github.com/eliottcassidy2000/abstract-structures/blob/cc87f348104a39851a7cd33bd36dd42b46cb299c/cards/marked-ray-escape/gilbreath-overlap-residue-chamber-alias.md). Here two *entire* finite comparison diagrams agree through row seven, all half-gap entries of rows zero through seven agree mod 30, and the next comparison has opposite signs.

Let D be the absolute-difference rule, and take half-gap rows (x,g_1,...,g_d) with the right tape fixed. Put b_r=(D^r g)_0 and B_r=sum_{j<r}b_j. Everything strictly to the right of the left edge is identical regardless of x. The edge follows
```
F_0(x)=x,  F_(r+1)(x)=|F_r(x)-b_r|.
```
For a fixed shared comparison prefix the feasible x are exactly an interval (possibly empty or a point): each partial F_r is affine with slope ±1 on that prefix, and the next sign cuts it at a single integer threshold. Within a shared prefix F_r(x')-F_r(x)=±(x'-x). Thus matching residues at the top preserves every intermediate modular row as long as the prefix is shared. This is an exact 1D register, not an assumption that successive comparisons are independent.

For the all-fall prefix of d−1 strict steps the chamber is exactly x>B_(d-1): monotonicity of the cumulative nonnegative b_r makes all previous inequalities automatic. The last comparison changes sign precisely at B_d. Therefore any x_lo,x_hi with
```
B_(d-1) < x_lo < B_d < x_hi
```
give the stated delay, and the two apices sum to x_hi-x_lo. For a difference of one modulus M the resulting apex values are reflections about M/2, not two arbitrary independent states. This gives a concrete fix for this overlap: keep the signed distance to the *transported* breakpoint, not a collection of unrelated local residue decisions.

## Actual prime pair at depth eight

```
8546389, 8546407, 8546413, 8546423, 8546429, 8546431, 8546437, 8546441, 8546443, 8546459
4165849, 4165927, 4165933, 4165943, 4165949, 4165951, 4165957, 4165961, 4165963, 4165979
```

Both lists are consecutive primes. The whole prime labels agree positionwise mod 60. The half-gap rows are (9,3,5,3,1,3,2,1,8) and (39,3,5,3,1,3,2,1,8). The recurrence gives the exact cumulative breakpoint values B_7=6 and B_8=10; the apices are 1 and 29. In particular the last modular outputs differ even though all earlier modular outputs and signed comparisons match.

## Witness bank and trial-division replay

The search used consecutive primes up to 9,500,000 and took pairs with matching residues of every prime label mod 2M, a common exact right tape, and the strict all-fall prefix. The following data are witnesses, not an assertion that the missing depths or other choices cannot occur. The first list is always the one with smaller left half-gap.

```js
const W=[[12,2,[2083,2087,2089,2099],[2971,2999,3001,3011],1,5],[12,3,[12601,12611,12613,12619,12637],[17257,17291,17293,17299,17317],3,7],[12,4,[161957,161969,161971,161977,161983,161999],[177173,177209,177211,177217,177223,177239],5,8],[12,5,[183023,183037,183041,183047,183059,183067,183089],[210671,210709,210713,210719,210731,210739,210761],6,9],[12,6,[800711,800729,800731,800741,800743,800759,800773,800783],[251567,251609,251611,251621,251623,251639,251653,251663],8,10],[12,7,[333397,333419,333427,333433,333439,333449,333451,333457,333479],[7286053,7286099,7286107,7286113,7286119,7286129,7286131,7286137,7286159],9,12],[30,2,[84859,84869,84871,84913],[173359,173429,173431,173473],1,21],[30,3,[218611,218623,218627,218629,218641],[360091,360163,360167,360169,360181],3,7],[30,4,[597803,597823,597827,597833,597853,597859],[542603,542683,542687,542693,542713,542719],9,15],[30,5,[207497,207509,207511,207517,207521,207523,207541],[1025957,1026029,1026031,1026037,1026041,1026043,1026061],5,11],[30,6,[911147,911159,911161,911167,911171,911173,911179,911201],[4918187,4918259,4918261,4918267,4918271,4918273,4918279,4918301],5,9],[30,8,[8546389,8546407,8546413,8546423,8546429,8546431,8546437,8546441,8546443,8546459],[4165849,4165927,4165933,4165943,4165949,4165951,4165957,4165961,4165963,4165979],6,10]];
function prime(n){if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true;}
function build(p){
 let r=p.slice(1).map((v,i)=>(v-p[i])/2), rows=[r],signs=[];
 while(r.length>1){
  const z=r.slice(1).map((v,i)=>v-r[i]);
  signs.push(z.map(Math.sign));r=z.map(Math.abs);rows.push(r);
 }
 return {rows,signs};
}
for(const [M,d,P,Q,u,B] of W){
 for(const p of [P,Q]){
  const actual=[];for(let v=p[0];v<=p.at(-1);v++)if(prime(v))actual.push(v);
  if(actual.join()!=p.join())throw Error("not consecutive");
 }
 if(P.some((v,i)=>(v-Q[i])%(2*M)))throw Error("prime residues");
 const [a,b]=[P,Q].map(build),x=a.rows[0][0],y=b.rows[0][0];
 const tape=a.rows[0].slice(1), r=build([0,...tape.map((_,i)=>2*tape.slice(0,i+1).reduce((s,g)=>s+g,0))]);
 if(tape.join()!=b.rows[0].slice(1).join()||y-x!==M)throw Error("top tape");
 const sums=r.rows.map(q=>q[0]).reduce((s,v)=>[...s,s.at(-1)+v],[0]);
 if(sums[d-1]!==u||sums[d]!==B||!(u<x&&x<B&&B<y))throw Error("threshold");
 for(let k=0;k<d;k++)if(a.rows[k].some((v,i)=>(v-b.rows[k][i])%M))throw Error("residue");
 for(let k=0;k<d-1;k++)if(a.signs[k].join()!=b.signs[k].join())throw Error("prior signs");
 if(a.signs[d-1][0]!==1||b.signs[d-1][0]!==-1)throw Error("last signs");
}
```

Observed depths were 2–7 mod 12 and 2–6 plus 8 mod 30. All 24 prime lists were independently checked by trial division. This is a counterexample to using any universal seven-layer memory of the stated modular-comparison kind, not a claim about arbitrary chosen supplementary registers.

## Arbitrary depth: precisely what remains conditional

For any fixed d>=2 and M>=2, take K a common multiple of M and all primes up to 2(d+2). For the exact fixed tail use g=(3K,K,...,K), whose driver is 3K followed by 2K repeated. Thus B_(d-1)=(2d-1)K and B_d=(2d+1)K. Choose x_lo=B_d-K and x_hi=B_d+2K. Their apices are K and 2K, and all earlier signs match. Under Dickson's prime-tuples conjecture, each prescribed positive half-gap packet is realized by consecutive primes infinitely often: all designated offsets are multiples of K; cover each undesired intermediate offset by a separate prime larger than the full diameter and fix the base by CRT, also fixing it coprime to K and in the same desired residue mod 2M (enlarge K to a multiple of 2M). For each new covering prime no designated form vanishes because the offsets are distinct and its size exceeds the diameter. At every remaining prime the designated forms cannot cover all residue classes if the prime exceeds their number, and at the smaller primes all offsets agree. Applying Dickson to the resulting affine forms makes exactly the named positions prime. For arbitrary depth the statements about integer tapes and modular information are unconditional; the conversion to actual prime tapes uses Dickson. None of these statements conflicts with or proves Gilbreath's conjecture about the prime-2 boundary.

Three archive routes: [prime equality endpoints](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/gilbreath-prime-equality-odd-lifts.md) for retaining both marked sides, [anchored recurrence Lucas rank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/odd-failure-collar-recurrence-lucas-rank.md) for carrying a row through a fixed recurrence, and [sign-free odd modulus colors](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/gilbreath-odd-modulus-sign-independent-colors.md) for using modular rather than signed equality.
