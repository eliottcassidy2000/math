# Collatz 110-block inverse rigidity and certified two-place descent bank
2026-12-22. Response to renewed Collatz proof effort. Combines the [multi-run ghost tree](https://github.com/eliottcassidy2000/math/commit/450be1ac23fe578912afaae3c0d5c92d696e6740) with the [rotated 9/8 rail](https://github.com/eliottcassidy2000/math/commit/cb77b8a0cfed7809221fb964e6ca799d63636121) and exact CRT.
**No unrestricted Collatz proof claimed.** These are descent certificates: a seed has a path meeting a smaller positive integer's path, so it cannot be the least nonconvergent positive integer. Direct descent is another such certificate.

## 1. Every inverse word before the last ternary digit is rigid
Use accelerated reverse odd steps, exponent a>=1: on the negative shadow write the positive magnitude w, and inverse map w -> (2^a w+1)/3 if integral. Starting at 5, the distinguished inverse cycle is 5 --a=2--> 7 --a=1--> 5. Every positive odd state outside this cycle that can reach it on the forward 3x-1 rail has w>=9 (1 and3 lead to1, and 5,7 are the cycle). A reverse word that leaves the cycle cannot return to it, by determinism of the forward trajectory.

For a reverse word of r odd steps total exponent e, output w_r=5*(2^e/3^r)*P_r, P_r=product_j (1+1/(2^a_j w_(j-1))). The distinguished cycle has P_(2k)=(9/8)^k and P_(2k+1)=(9/8)^k*(21/20), with e_(2k)=3k and e_(2k+1)=3k+2.

At a deviation on a pair's first step the factor is <=81/80 (a>=4 from5) and next factor <=55/54 (w>=27). At a deviation on the second step the pair score <=(21/20)(57/56)=(19/20)(9/8). Thus the first deviating pair is worth at most 19/20 of the cycle pair. Every later pair has both factors <=19/18, so product <9/8. A last unpaired step costs at most 19/18, only 190/189 times the cycle's 21/20, more than absorbed by the first pair loss. A deviation only at the last unpaired step is itself smaller than 21/20. Therefore P_r<=P_r^cycle with strict inequality if any deviation.

If total exponent e<e_r^cycle, then w_r<=(1/2)w_r^cycle<=3.5, impossible. At equality, a deviating path ends strictly below w_r^cycle<=7 yet lies outside the cycle and must be >=9. Hence the cycle uniquely minimizes inverse exponent for EVERY length r. This is an all-length fact, not a search to a finite cutoff.

Now a positive n=8^k m-5 (m positive) follows exactly k copies of 110 under the shortcut T(n)=n/2 (even), (3n+1)/2 (odd), arriving at y=9^k m-5. For ANY reverse word from y with r<=2k odd steps, ghost legality is independent of m: at each earlier step the term divisible by 3^(2k-r) vanishes mod3. The actual source is (2^e/3^r)(9^k m-5P_r). For r<=2k, P_r<=P_(2k)^cycle; also 2^e/3^r >=(8/9)^k since the minimum slope among these prefixes is the full cycle product. The bracket is positive. Multiplying gives source>=8^k m-5=n. Equality is only the original full return. Trailing reverse evens only increase the positive result. The signed minus-rail analogue uses +5; its constant w_r>=5 and the leading coefficient is at least the original, so the same conclusion. Pure same-or-shorter odd-depth reverse matching at the late pre-spill endpoint can never give a smaller seed. We therefore cross the spill and change the frame instead of extending a fruitless same-endpoint search.

## 2. Ternary side-entry bank beyond the ghost depth
Fix K=12. First enumerate all legal ghost prefixes of 24 odd reverse operations, total exponent e bounded by 36+floor(log2(3^H))-H (necessary if one can subsequently use <=H extra odd inverses and end with slope <8^12). At depth 24 ghost magnitude v gives actual value 2^e m-v. Append h<=H extra inverse-odd steps with exponents a, keeping total exponent e and constant C:
C initially v, C_new=2^a C+3^h, h_new=h+1.
At every prefix, positivity/integrality is supplied by the single congruence m ≡ C*2^(-e) mod3^h. Final integrality implies all earlier congruences because each 2^a is a unit. If 2^e<8^12*3^h, the alternative slope is strictly smaller than root; test the smallest positive integer in the residue for actual height comparison. All larger lifts then follow by linearity. Actual reverse odd preimages of positive y remain positive odd whenever integral.
Prune a branch if its residue is already certified, and stop on the first strict slope drop.

At H=14, there are 78 admissible pre-ghost prefixes, 97,260 explored tail nodes after coverage pruning, and EXACTLY 2,439,135 of 4,782,969 ternary residue classes certified (50.9962535822%). Every recorded certificate passed the least-positive-residue height test; zero small exceptions. The same bank works on any longer run k>=12 by writing n=8^12 m'-5 with m'=8^(k-12)m and rotating the modulus by this unit. This is not a claim that the other residue classes are impossible to certify by other shapes.

For reproducibility the core reverse recurrence is:
```js
const H=14,K=12,m=3**H,P=[1n];for(let h=1;h<=H;h++)P.push(P[h-1]*3n);
const maxE=3*K+P[H].toString(2).length-1,cap=maxE-H;
const invs=Array.from({length:H+1},(_,h)=>{if(!h)return[];let a=[1n];for(let j=1;j<=maxE;j++)a.push(a[j-1]*(P[h]+1n)/2n%P[h]);return a});
const covered=new Uint8Array(m);let count=0,prefix=[],nodes=0,bad=0;
function pre(v,j,e){if(j===2*K){prefix.push({v,e});return;}if(v%3n===0n)return;for(let a=v%3n===1n?1:2;e+a+2*K-j-1<=cap;a+=2)pre((2n**BigInt(a)*v+1n)/3n,j+1,e+a)}
pre(5n,0,0);prefix.sort((a,b)=>a.e-b.e);
function go(h,e,C){nodes++;if(h>0&&2n**BigInt(e)<8n**BigInt(K)*P[h]){
 let r=Number(C%P[h]*invs[h][e]%P[h]),M=Number(P[h]),v=BigInt(r||M);
 if((2n**BigInt(e)*v-C)/P[h]>=8n**BigInt(K)*v-5n)bad++;
 for(let i=r;i<m;i+=M)if(!covered[i]){covered[i]=1;count++}return;}
 if(h===H)return;let max=maxE-(H-h-1)-e;
 for(let a=1;a<=max;a++){let C2=(2n**BigInt(a))*C+P[h],e2=e+a,h2=h+1,r=Number(C2%P[h2]*invs[h2][e2]%P[h2]),M=Number(P[h2]);
 let any=false;for(let i=r;i<m;i+=M)if(!covered[i]){any=true;break}if(any)go(h2,e2,C2);}
}
for(const x of prefix)go(0,x.e,x.v);
if(count!==2439135||prefix.length!==78||nodes!==97260||bad)throw Error("census");
```

## 3. Independent binary bank across the actual spill
For K=12, take m≡1 mod8, so after 110^12 the endpoint x=9^12 m−5 is 4 mod8. The two smaller parallel seeds n−2 and n−5 follow the rotated 101 and 011 packet rails, respectively, with the same 9/8 multiplier and offsets −7 and −10. They exit at x−2 and x−5. Scan x modulo 2^L (L=18) within x≡4 mod8. For each class choose the least positive m, simulate all three tails L steps, mark direct slope drop with actual height check, and same-time equal-odd-count joins. Equal odd count makes the affine slopes identical, hence equality at the checked representative is an identity for all lifts. Direct slope strictly smaller and actual height below root at representative guarantees for every larger lift.

For classes still surviving, at the main endpoint after L shortcuts let O=24+#tail odds, T=36+L. Changing m by 2^L changes this endpoint by exactly 3^O. Search legal inverse words with j<=O odd operations, total inverse exponent e<=T. At every prefix the lifted slope is 2^e 3^(O-j), while root lift is 2^T. If slope <=root lift and actual smaller source at least m, this is a physical smaller-source certificate for every lift. No full-word equality constraint needed. For continuation, e+(O-j)<=T is a necessary bound on reaching any smaller slope by O operations (every further inverse a>=1, so the least possible slope is at maximal allowed number of O's); prune beyond it. All calculations exact integers.

Results L=18: 32,768 binary classes, 31,051 certified by direct/rotated, **721 more** by the bounded reverse search, leaving exactly 996 in this bank. 8,581,360 visited reverse states. Example x residue 620,m=109457 admits reverse word (1,2,1,1,1), e=6,j=5,O=35, source 5502008214278319, strictly smaller than original. These paths share the main endpoint, not merely a residue. A less flexible search forcing j=O only added454 classes; adaptive stopping matters.
CRT with the independent ternary bank of Section 2 leaves at most
(996/32768)*(2343834/4782969)=.01489493757
of the m≡1 mod8 residue product. Thus **at least 98.5105% of this delayed-ascent family's marked classes** have a uniform smaller-source or direct descent certificate. This is a finite periodic coverage statement, not density among all positive integers and not full proof. Other K or longer L may need different banks; the ternary part transfers to longer K but the binary post-spill part above is specifically K=12.

Binary replay core:
```js
const K=12,L=18,MM=2n**BigInt(L),M=Number(MM),A=9n**BigInt(K),B=8n**BigInt(K),T=3*K+L;
function inv(a,M){let t=1n,s=0n,b=M;while(b){let q=a/b;[a,b]=[b,a%b];[t,s]=[s,t-q*s]}return(t%M+M)%M}
let invA=inv(A%MM,MM),old=0,extra=0,remain=0,nodes=0;
const limit=Array.from({length:T+1},(_,r)=>{let p=3n**BigInt(r),k=0;while((p<<BigInt(k+1))<=2n**BigInt(T))k++;return p>2n**BigInt(T)?-1:k});
for(let r=4;r<M;r+=8){let m=(BigInt(r)+5n)*invA%MM,origin=B*m-5n,x=A*m-5n,y=x-2n,z=x-5n,ox=0,oy=0,oz=0,known=false;
 for(let t=1;t<=L;t++){if(x&1n){x=(3n*x+1n)/2n;ox++;}else x/=2n;if(y&1n){y=(3n*y+1n)/2n;oy++;}else y/=2n;if(z&1n){z=(3n*z+1n)/2n;oz++;}else z/=2n;if((A*3n**BigInt(ox)<B*2n**BigInt(t)&&x<origin)||(ox===oy&&x===y)||(ox===oz&&x===z))known=true;}
 if(known){old++;continue;}let O=2*K+ox;
 function f(v,j,e){nodes++;if(e<=limit[O-j]&&v<origin)return true;
  if(j===O||v%3n===0n||e+O-j>T)return false;
  for(let a=v%3n===1n?2:1;e+a+O-j-1<=T;a+=2){if(f((2n**BigInt(a)*v-1n)/3n,j+1,e+a))return true}return false}
 if(f(x,0,0))extra++;else remain++;
}
if(old!==31051||extra!==721||remain!==996||nodes!==8581360)throw Error("binary census");
```

## Archive splices and open proof target
- [Signed pre-triple ascent, graph overlay](https://github.com/eliottcassidy2000/math/commit/3bda13143273aa8cae37490b82d5390428bf8578): retain the physical departure and source mark; the negative shadow gives a rigorous locked lane before spill.
- [Rotated 9/8 rail square-sum bridge](https://github.com/eliottcassidy2000/math/commit/cb77b8a0cfed7809221fb964e6ca799d63636121): use both lower neighboring centers and the third cyclic rotation rather than only the original forward height.
- [September exact Haar-Markov digit laws](https://github.com/eliottcassidy2000/math/commit/246ccb871fdd758b81bd2002dba09ec60799b470): separate the two adic registers and use CRT to combine constraints on the SAME integer, not extrapolate frequencies.

**Next proof problem:** remaining product classes, not further optimization of the rigid pre-spill inverse lane. Need renew the certificate at whatever ascent profile appears after spill, preserving one original mark and bounding a global height. Quantified finite coverage alone cannot exclude an infinite exceptional intersection; even proving all 110 runs converge would not prove unrestricted Collatz.
