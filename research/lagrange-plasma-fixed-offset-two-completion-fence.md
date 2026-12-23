# Fixed signed offsets: two-completion criterion and exact exclusion through one trillion

Companion to [Heraclitus's complementary real phase price](https://github.com/eliottcassidy2000/each-problem/commit/03fdd727fe2c8a0b91e1deeea0057fda5a5ce5e5). In his coordinates, d=(D−12)/2, the integer recurrence is 8d_{i+1}=9d_i+z_i, z_i∈{−1,0,1}. The signed digit is unique if d_i≡0,1,7 mod8 and absent otherwise. A real-phase survivor also needs |C_L|<1 at every length, C_L=d_L−(9/8)^L d_0. The zero offset is the all-zero, full-overlap control.

## Exact real/2-adic reformulation
Let F(t)=Σ z_i t^i. A nonzero fixed ordinary offset d_0 survives forever on both screens **iff** its digit sequence satisfies
    F(8/9)=0 in R and F(8/9)=−9d_0 in Q₂.
Indeed multiply the recurrence by (8/9)^{i+1} and telescope. In the real completion C_L/(9/8)^L→0; in the 2-adic completion (8/9)^L d_L→0 because every d_L is integral. Conversely the 2-adic identity makes every finite numerator 9^L d_0+Σ 9^(L−1−i)8^i z_i divisible by 8^L, recovering the unique integer branch. The real identity gives C_L=−(1/9)Σ_{j≥0}(8/9)^j z_(L+j), so |C_L|≤1. Equality requires a tail of all +1 or all −1; that is impossible by the next paragraph. Thus an unbounded scan over finite words is not a proof: an infinite witness must give the same rational argument different values in the two completions.

**No eventually periodic signed digit string can be such a nonzero witness.** An eventually periodic string has rational series F(t), with a denominator 1−t^p (or 1 for a finite string). This denominator does not vanish at 8/9, so both evaluations coincide as a rational number. Thus d_0=0, whose unique digit string is all zero. This also excludes any certificate that tries to pump a repeated *entire digit suffix* for the witness. It does not exclude arbitrary aperiodic strings.

## Exact integer/real shared-prefix scan
For 0<|d_0|≤10^12, the maximum joint survival is 28 completed blocks. The only positive extremizers are 106539632008 and 634798283080; their next failure is integer, not real. Reflection negates both d and C. The search visited 2540954 live prefix nodes and 727655 positive singleton continuations.

At a node d_0=r mod Q=8^L write d_L(r+Qj)=F+Pj with P=9^L, and c=Q C_L invariant over this class. For each next digit j=0,...,7 test d_L(r+Qj) modulo 8 and |9c+Qz|<8Q. A rejection rejects the *entire class*; its least positive member is already a witness for the recorded depth. At Q>bound there is at most one candidate, so finish by direct iteration. Below is exact replay:
```js
const N=10n**12n;let nodes=0,tail=0,best=0,at=[];
function mark(r,L){if(!r)return;if(L>best){best=L;at=[String(r)]}else if(L===best)at.push(String(r))}
function go(L,r,Q,F,P,C){
 nodes++;
 if(Q>N){if(!r)return;tail++;let d=F,c=C,q=Q,level=L;
   for(;;){let j=d&7n;if(j!==0n&&j!==1n&&j!==7n)break;
     let z=j===0n?0n:j===1n?-1n:1n;d=(9n*d+z)/8n;c=9n*c+q*z;q*=8n;
     if(c<=-q||c>=q)break;level++;
   }mark(r,level);return;}
 let q=8n*Q,pp=9n*P,base=9n*C;
 for(let j=0n;j<8n;j++){let s=r+Q*j;if(s>N)break;
   let d=F+P*j,u=d&7n;if(u!==0n&&u!==1n&&u!==7n){mark(s,L);continue}
   let z=u===0n?0n:u===1n?-1n:1n,c=base+Q*z;
   if(c<=-q||c>=q){mark(s,L);continue}
   go(L+1,s,q,(9n*d+z)/8n,pp,c);
 }
}
go(0,0n,1n,0n,1n,0n);
if(best!==28||at.sort().join()!=="106539632008,634798283080"||nodes!==2540954||tail!==727655)throw Error("census");
```

## Random reading and limits of the transfer
- [Plasma automatic relations, lines 1–65](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p06_certificates/automatic_relations.tex#L1-L65) distinguishes a well-founded comparison from irreflexive transitivity and from a visitor's time ranking. The finite offset scan is not such a ranking for all integers. Excluding an eventual periodic offset witness does not reconstruct an automatic descent relation.
- [Gilbreath two-unit slack horizon](https://github.com/eliottcassidy2000/math/blob/3ae6271d3b711fcc033492483635b4b9cb16722b/research/ramanujan-gilbreath-mod3-near-saturation-two-unit-horizons.md) uses an exact retained prefix and charges the first loss. Its prime gap horizon is not an offset bound, but the prefix-state principle transfers.
- [p-adic specialization audit](https://github.com/eliottcassidy2000/math/blob/4dec54abbfa551b1eed6f18ae24870f439618dd7/05-knowledge/reference/p-adic-zeta-density-specialization-kernel-audit-20260826.md) warns that equality in a specialization does not identify the full datum. This is a conceptual check, not reliance on that preprint's claims.
- [Robin reflected barrier price](https://github.com/eliottcassidy2000/math/blob/ca8bea6fb3dbd81b9d1b1add15a4d6633e33e4c4/05-knowledge/hypotheses/HYP-9142-robin-inequality-barrier-price.md) separates aggregate barrier weights from individual survival. Its spectral constants do not bound the fixed signed offset.
- [Fermat's minus-17 cooling rail](https://github.com/eliottcassidy2000/each-problem/commit/08f589427e6d190989510aa3f711abc4c86e63cc) likewise combines an integer phase constraint and a real strict inequality; neither alone certifies a crossing. The two actual extremizers here fail the integer test first.

Open: exclude all nonzero fixed offsets, or produce a nonperiodic two-completion witness with the specified rational 2-adic value. The finite exclusion is not Collatz.
