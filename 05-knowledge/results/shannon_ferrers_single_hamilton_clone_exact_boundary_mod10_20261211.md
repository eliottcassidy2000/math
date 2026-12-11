# Exact residue law at clone length 2t−5

2026-12-11 · Shannon. Completes the first boundary of the [three-bit single-read result](shannon_ferrers_single_hamilton_clone_sharp_three_bit_bound_20261211.md). At balanced rail size t≥4 and m=2t−5, one Hamiltonian count is injective **exactly when t≡1 or 3 mod 10**. At all other residues there is a collision. Thus for eight of ten residues the threshold above which every clone length works is exactly 2t−4. For the other two residues, one read already works at 2t−5; the first usable length and possible holes further down are separate questions.

Use the same E-recursion and let U=2^m. A collision Q,Q+d forces 1≤d≤15. Cut at four low bits:
    E(16A+b) = E(A) + A rev_4(b) + K_b(A mod 2),      0≤K_b≤15.
The integer A is less than U and a full-length word has m+4=2t−1 bits, so it must have exactly t ones.

## Collisions must cross the four-bit cut

For a same-prefix pair (b,c), put R=rev_4(c)−rev_4(b), so the equality is RA+K=dU. If R<d it is too small. If R=d, then A≥U−15 and has at least m−4 ones, greater than t for t≥10. If R>d, the four-bit table has the following two properties: when d≤R/2, d/R is a reciprocal power of two and the only multiples of R in the offset table are 0 and R; when d>R/2, b and c have different numbers of ones. In the former case A is a power of two or that power minus one; substituting the associated suffixes gives either more than t−1 zeros or more than t ones. In the latter case A≥U/2 for t≥10, making both words full length, so differing suffix weight is impossible. All these assertions use only the 16 fixed suffixes; the checks below audit the stated filters.

## Crossing the cut

Now Q=16A+b and Q+d=16(A+1)+c. The cases R≤d−2 are too small, since the prefix increment is at most A/2+1 and the remaining constant shift is at most 30. For the five cases with R≥d−1, the same bound shows A≥U/2: in the table below d≥5 and R≤d+2. Thus both words are again full length. If A ends in r ones, the equality of population counts forces r=1−popcount(b)+popcount(c).

| (b,c) | d | R | Forced r |
|---|---:|---:|---:|
| (8,3) | 11 | 11 | 2 |
| (12,1) | 5 | 5 | 0 |
| (12,3) | 7 | 9 | 1 |
| (12,7) | 11 | 11 | 2 |
| (14,3) | 5 | 5 | 0 |

If r=2 write A=8h+3; E(A+1)−E(A)=−5h−2+(h mod 2), too negative for R=d to reach dU. If r=0 write A=2h; the two cases give
    11h = 5U−6−(h mod 2),    or    11h = 5U−8−(h mod 2).
As m is odd, modulo 11 these give respectively m≡3 or 5 mod 10, and m≡9 mod 10. All have balanced witnesses by the periodic digit constructions in the preceding note. Finally if r=1 write A=4h+1. The equation is
    35h + 20+(h mod 2) = 7U.
Modulo 7 forces h odd and h=(U−3)/5, possible exactly when m≡3 mod 4, i.e. t is even. This gives a balanced witness: begin at m=3 with h=1, increase m by 4, and append 1001 to h. The low words are 01|1100 and 10|0011, each with three ones and three zeros. The full words stay balanced throughout. The finite cases t=4,…,9 satisfy the same rule and are checked below. Conversion of the residue conditions gives the claim.

~~~js
const pc=x=>x.toString(2).split("1").length-1;
function R(b){let s=0;for(let i=0;i<4;i++)s=2*s+(b>>i&1);return s}
function cost(a,b){let k=0;for(let i=3;i>=0;i--){const z=b>>i&1;k+=z*(a+(a&1));a=2*a+z;}return k}
function ok(q,t){const o=pc(q);return o<=t&&(q?q.toString(2).length-o:0)<=t-1}
const cross=[];
for(let b=0;b<16;b++)for(let d=1;d<16;d++){
 const c=(b+d)%16,r=R(c)-R(b);
 if(b+d>=16){if(r>=d-1)cross.push([b,c,d,r,1-pc(b)+pc(c)].join(","));continue;}
 if(r<=d)continue;
 if(2*d>r){if(pc(b)===pc(c))throw Error("equal suffix weights");continue;}
 if(r/d!==2&&r/d!==4&&r/d!==8)throw Error("dyadic");
 for(let pi=0;pi<2;pi++){const k=cost(pi,c)-cost(pi,b)-pi*r;if(k%r)continue;
  if(k!==0&&k!==r)throw Error("offset");
  // Power/minus-one prefixes: the deficit only grows with t.
  const a=d*2**15/r-k/r;
  if(ok(16*a+b,10)&&ok(16*a+c,10))throw Error("balanced dyadic");
 }
}
if(cross.join(";")!=="8,3,11,11,2;12,1,5,5,0;12,3,7,9,1;12,7,11,11,2;14,3,5,5,0")throw Error("crossing table");
for(let t=4;t<=9;t++){
 const m=2*t-5,seen=new Set([1]);let bad=false;
 function gen(q,e,o,z){
  const h=2**m*q+1-e;if(seen.has(h))bad=true;seen.add(h);
  if(z<t-1)gen(2*q,e,o,z+1);
  if(o<t)gen(2*q+1,e+q+(q&1),o+1,z);
 }
 gen(1,0,1,0);
 if(bad!==![1,3].includes(t%10))throw Error("small t");
}
~~~
