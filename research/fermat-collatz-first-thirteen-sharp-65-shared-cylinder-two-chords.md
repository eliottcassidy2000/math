# First shared fresh-join phases at length 65 after the odd chord locks

Fix the first-thirteen experiment and notation of [Hadamard's joint dyadic gates](https://github.com/eliottcassidy2000/math/blob/b6f898417098517e5a23e792e5f487bee3de39f5/research/collatz-missed-phase-first-thirteen-joint-dyadic-chord-gates.md). Use shortcut (T), (x\ge27584393904123), and (x=1019+512\cdot3^{14}(r+16v)), with (r=12,14). For each allowed landing, ask which ternary seed phases have an ordinary smaller source with a fresh incoming edge and at most (R) reverse steps. A named square chord is (x+T^j(x)). The rival itself need not be square.

**After the odd-prime chord locks, the retained landings have pairwise disjoint ternary hit sets through (R=64). At (R=65) the only overlap is the pair of landings 5 and 12 on branch (r=12), on exactly two residues (v=195256728181,259479247267\pmod{3^{24}}). Both survive a joint square-chord test at every prime.** This is local solvability, not an integer double-square example or a Collatz proof.

## Why the two tests must be kept separate

With just the earlier dyadic landing shortlist, the first overlaps are at (R=62), exactly two residues on each branch: (2,12) on (r=12), and (2,13) on (r=14). Those shared addresses even pass the local square tests at 2 and 3, but they cannot give two square chords: at landing 2 the chord is ((13x+5)/4\equiv11\pmod{13}). The [odd locks of the parallel session](https://github.com/eliottcassidy2000/math/blob/c93d48a49b1d4d4d08be75f130592d98f604a399/research/collatz-first-thirteen-odd-chord-locks-all-length-under-032-percent.md) also remove 11 mod 8609 and 13 mod 5 from branch 14; i.e. they remove the *landing* 11 or 13 using that stated modulus. Retained lists are (5,10,12,13) and (5,8,10), respectively.

For the longer pair on branch 12 the two minimal-certificate row pairs read:
  
| v mod 3^24 | Reverse lengths (landing 5, landing 12) | v mod landing-12 modulus |
|---:|:---:|:---|
| 195256728181 | 65, 59 | 39848446 mod 43046721 |
| 259479247267 | 65, 64 | 294940126 mod 1162261467 |

At depth 64, the exact relative ternary measures of the disjoint hit sets, before imposing any further chord test, have a common denominator (3^{22}):
  
| branch | landing:numerator |
|---|---|
| 12 | 5:167265, 10:12528, 12:536571, 13:243 |
| 14 | 5:167265, 8:2619, 10:12528 |

## The local simultaneous square gate

Write (v=s+3^{24}t) on either overlapping class. The chord forms are (Q_5^2=(113x+85)/32) and (Q_{12}^2=(10657x+13349)/4096). In the two classes in table order, the shared choices (t=11,13) respectively make both chords nonzero squares in both the 2-adic and 3-adic integers by the valuation and unit tests. Those are open conditions in the dyadic register, not equations over the ordinary integers.

For (p\ge5) the seed progression coefficient is a unit and (x) is free. Eliminate (x) to obtain (10657Q_5^2-14464Q_{12}^2=-18831). Outside (p=113,10657,6277), the equation is a nondegenerate binary norm form over `F_p` with nonzero right hand side: in the split case products represent all units, and in the nonsplit case the quadratic field norm is onto. Such points are smooth and lift. The exceptional primes have explicit nonzero pairs ((18,1),(1,10210),(1,6108)), respectively, each smooth at its stated prime. At each odd prime at least one chord form allows reconstructing (x) with unit coefficient. So no single-prime obstruction, or finite collection of such congruence obstructions, remains on either displayed progression. Producing positive *integer* square chords on the progression still requires a single integral Pell-type solution; local witnesses do not supply one. The test here keeps the coarse dyadic word, not an arbitrarily prescribed finer depth-64 dyadic cylinder.

## Why the finite audit is exhaustive

Track (x=X+S t) and the current source (Y+A t) on the same ternary progression, and require all lifts above the seed floor. The inverse maps are (2z) and ((2z-1)/3), the latter allowed only at (z=2\bmod3). The first inverse differs from the marked predecessor. Every visited lower-hit node in this replay is lower on the entire eligible progression, as checked by the least eligible lift and the slope; it covers all of its descendants on that landing. Branches failing the relaxed all-odd lower bound ((Y+1)(2/3)^{R-d}-1) by both slope and intercept cannot hit at any remaining length. The minimum allowed (x) is large enough that all legal inverse paths within these budgets are positive. Reduce each landing list to an antichain under containment. Two cylinders intersect precisely when the smaller modulus agrees on the deeper marked residue, so no other seed phase can hide in the overlap. Monotonicity in (R) fills all smaller cutoffs.

## Replay (JavaScript, exact BigInt)

```js

function census(R,r0){
const X0=1019n+512n*3n**14n*BigInt(r0),S0=8192n*3n**14n,L=27584393904123n;
const P=[1n],Q=[1n];for(let i=0;i<R;i++){P.push(3n*P.at(-1));Q.push(2n*Q.at(-1));}
const mod=(a,m)=>(a%m+m)%m;
const out=[];let y0=X0,a0=S0;
for(let j=1;j<=13;j++){
 const odd=y0%2n===1n;
 if(a0%2n)throw Error("forward");
 y0=odd?(3n*y0+1n)/2n:y0/2n;a0=odd?3n*a0/2n:a0/2n;
 if(!(r0===12?[2,5,10,12,13]:[2,5,8,10,11,13]).includes(j))continue;
 const hits=[];let n=0;
 function visit(y,a,r,M,d,w){
 n++;const X=X0+S0*r,S=S0*M,h=X>=L?0n:(L-X+S-1n)/S;
 const Y=y+a*h,xx=X+S*h;
 if(d&&(a<S||Y<xx)){
 if(!(a<=S&&Y<xx))throw Error("height exception");
 hits.push([r,M,d,w,y,a]);return;
 }
 if(d===R)return;
 const l=R-d;
 if(a*Q[l]>=S*P[l]&&(Y+1n)*Q[l]>=(xx+1n)*P[l])return;
 if(d||odd)visit(2n*y,2n*a,r,M,d+1,w+"0");
 if(!d&&odd)return;
 if(a%3n===0n){if(mod(y,3n)===2n)visit((2n*y-1n)/3n,2n*a/3n,r,M,d+1,w+"1");}
 else {let i=0n;while(mod(y+a*i,3n)!==2n)i++;visit((2n*(y+a*i)-1n)/3n,2n*a,r+M*i,3n*M,d+1,w+"1");}
 }
 visit(y0,a0,0n,1n,0,"");
 out.push({j,n,hits,X0,S0,y0,a0});
}
return out;
}

function canon(A){const seen=new Map;for(const q of [...A].sort((a,b)=>a[1]<b[1]?-1:a[1]>b[1]?1:0)){let m=q[1],k=q[0];for(;m>1n;m/=3n)if(seen.has(k%m+":"+m))break;if(m===1n)seen.set(q[0]+":"+q[1],q);}return [...seen.values()];}
function join(A,B){let out=[];for(const [src,dst,swap] of [[A,B,0],[B,A,1]]){const M=new Map(src.map(q=>[q[0]+":"+q[1],q]));for(const y of dst)for(let m=swap?y[1]/3n:y[1];m>=1n;m/=3n){const x=M.get(y[0]%m+":"+m);if(x)out.push(swap?[y,x,y]:[x,y,y]);}}return out;}
const filtered=census.toString().replace("[2,5,10,12,13]:[2,5,8,10,11,13]","[5,10,12,13]:[5,8,10]");
const real=Function(filtered+";return census")();
function audit(R,r,scan) {
  const a=scan(R,r).map(z=>({...z,hits:canon(z.hits)}));
  return a.flatMap((z,i)=>a.slice(i+1).flatMap(w=>join(z.hits,w.hits).map(h=>[z.j,w.j,...h.map(q=>[String(q[0]),String(q[1]),q[2],q[3]])])));
}
for(const r of [12,14]){
 if(audit(61,r,census).length)throw Error("raw 61");
 const raw62=audit(62,r,census);if(raw62.length!==2||raw62.some(q=>q[0]!==2||q[1]!==r))throw Error("raw 62");
 if(audit(64,r,real).length)throw Error("filtered 64");
 const a=audit(65,r,real);
 if(r===14&&a.length)throw Error("branch 14");
 if(r===12&&(a.length!==2||a.some(q=>q[0]!==5||q[1]!==12)||a.map(q=>q[4][0]).sort().join()!=="195256728181,259479247267"))throw Error("filtered 65");
 console.log(r,a);
}
```
