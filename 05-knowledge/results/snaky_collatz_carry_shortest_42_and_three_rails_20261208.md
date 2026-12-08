# Snaky carry capacity: 24, 30, 36, 36, 42, then a near-linear bound

Follow-up to the [first complete mod-19 carry switch](snaky_collatz_19_shortest_carry_switch_20261208.md). The geometry is the marked honeycomb of actual four-overlap Snaky placements, not Maker–Breaker evolution. These are modular control results on Collatz words, not integer descent.

## Exact shortest full boards through mod \(19^6\)

For given length n and odd count s, keep words returning to the same shore, incoming color and physical displacement, with affine rule \((3^s x+C)/2^n\) the identity mod 19. Call depth d full when the numerator address \(C/19\) covers every residue mod \(19^{d-1}\); equivalently the words can steer any fixed input to any output over its same first digit. The following are exact finite counts:

| Steps | Odd | Depth | Numerator addresses reached | Words per attained address |
|---:|---:|---:|---:|---:|
| 24 | 6 | 2 | 19 / 19 | 8–20 |
| 24 | 6 | 3 | 184 / 361 | |
| 30 | 12 | 3 | 361 / 361 | 94–158 |
| 30 | 12 | 4 | 6,853 / 6,859 | 1–18 |
| 36 | 18 | 5 | 130,321 / 130,321 | 6–47 |
| 36 | 18 | 6 | 1,753,280 / 2,476,099 | 1–10 |
| 42 | 24 | 6 | **2,476,099 / 2,476,099** | **16–82** |

The 42-step line contains **113,077,384** returning identity words. As proved in the previous note, eligible lengths are multiples of six and \(13s\equiv n\bmod18\). Below 24 the choices are singleton fixed-count classes; at 24, 30 and 36 all other eligible classes are all-even or all-odd singleton words. Therefore the shortest full lengths at depths 2 through 6 are exactly **24, 30, 36, 36, 42**.

At 30 steps the missing third-digit addresses \(C/19\bmod 19^3\) are \(0,485,493,3047,3079,5923\): even the zero numerator is missing. For self-return one needs \(C/19\equiv892x\bmod19^3\). Multiplying the missing set by \(892^{-1}\) gives the six excluded inputs \(0,39,88,1054,2152,2887\bmod19^3\). The input 27 lies on an allowed rail, 3507. This only certifies a legal word for some integers in that residue class, not a self-return of the actual integer 27.

## One-station shift controls three primes together

Use the two closed 12-step packets
\[
 P=E^6 O^6,\qquad Q=E^5O^6E.
\]
Why does Q close? An all-odd six-loop closes from every shore and incoming color; insert it at the fifth step of an all-even closed loop. The difference from the old two-lap swap is that the odd loop slides by **one station**, not six.

The shared slope is \(u=729/4096\); the numerator carries are \(2^6(3^6-2^6)\) and \(2^5(3^6-2^6)\), so their intercept difference is
\[
 \delta=\frac{665}{128}=\frac{(27-8)(27+8)}{128}
       =\frac{19\cdot5\cdot7}{128}.
\]
It has valuation exactly one at **each** of 5, 7 and 19. In particular at 7 this is better than swapping two whole laps, whose carry difference has valuation two. The packet multiplier has orders 2, 1 and 3 on these three first digits, respectively.

More generally let m be any positive integer coprime to 6, \(g=\gcd(m,665)\) and \(M=m/g\). Taking N packets with N divisible by 6 sets the slope to 1 mod g; both intercepts are zero mod g. Relative to the all-Q output, the differences are
\[
 \delta \sum_{j<N} b_j u^j,\qquad b_j\in\{0,1\}.
\]
Dividing by g leaves a unit coefficient modulo M. Thus a complete binary subset-sum cover of \(\mathbb Z/M\) gives the **entire** fiber over the starting residue modulo g, all at one length and one exact slope. At modulus 37, for example, there is no first-digit restriction from this pair because \(g=1\). No identification of the 19 Snaky fork types with residues is needed.

There is a related sharp threshold: **42 is the first length allowing a nontrivial equal-slope switch acting as the identity mod \(5\cdot7\cdot19\)**. Mod 19 forces n and s multiples of six as above; mod 5 additionally requires \(n-s\equiv0\bmod4\), so \(n-s\) is a multiple of 12. Mod 7 adds nothing when n and s are multiples of six. Inspecting the admissible counts below 42 leaves only singleton all-even or all-odd words. At 42 use \(E^{36}O^6\) and \(E^{35}O^6E\) with six odd steps. Both preserve the first digit on all three rails, and their difference has valuation one at each prime. This is distinct from the 42-step, 24-odd numerical census in §1.

## An elementary \(O(\log M\log\log M)\) cover

Here is a self-contained support bound (for general affine random walk context see [Eberhard–Varjú](https://arxiv.org/abs/2003.08117)). Write \(u=A/B=729/4096\) and assume M≥2. Pick \(H>A+B\) equal bins on the residue circle, with one centered at zero; let \(\ell=1+\lceil\log_B M\rceil\). The bin records \((u^i t/M)_{0\le i<\ell}\) distinguish frequencies t mod M. Indeed if two agree, centered differences \(r_i\) have \(|r_i|\le M/H\) and obey \(B r_{i+1}-Ar_i=0\) as integers, because they satisfy that congruence mod M and the absolute bound on its left side is less than M. Then \(B^{\ell-1}\mid r_0\), forcing it to vanish.

The one-block magnitude \(F(t)\) is \(\prod_{i<\ell}|\cos(\pi u^i t/M)|\). Each noncentral bin contributes at most \(\rho=\cos(\pi/(2H))<1\). Injectivity and summing all possible bin records give
\[
 \sum_{t\ne0}F(t)^R\le (1+(H-1)\rho^R)^\ell-1.
\]
For \(N=R\ell\) independent fair choices, the actual Fourier magnitude is \(\prod_{j<R}F(u^{j\ell}t)\). Hölder bounds its sum over nonzero frequencies by the same right side because u permutes frequencies. Choose R divisible by 6 with \(\rho^R\le1/(4H\ell)\). The sum is then <1; Fourier inversion makes every target's mass positive. For M=1 the statement is automatic. The constants from this argument are large; the small-depth table is more useful than the asymptotic inequality there. At modulus \(19^d\) this gives \(O(d\log d)\) steps, against the information lower bound \((d-1)\log_2 19\) for a binary word. The same proof now operates on all the 5/7/19 rails at once, and on other prime-to-six coordinates as stated above.

As before, each chosen forward word is legal on its own binary starting residue. CRT with the odd-modulus input gives actual positive integer representatives. There is no assertion that different turns can run from one fixed integer.

## Meet-in-the-middle replay

The code keeps absolute parity positions for the affine carry. The suffix is grouped against the **opposite physical displacement**, not simply an equal residue position. The first stage filters on carry mod 19 before constructing the deepenings.

~~~js
function census(n,s,d){
 const h=n/2,m=19**d,D=[[0,0],[1,0],[0,1]],I=new Map(),
 P3=Array.from({length:h+1},(_,k)=>3**k%m),
 P2=Array.from({length:n},(_,k)=>2**k%m),
 key=(k,c,x,y,r)=>(((k*3+c)*100+x+50)*100+y+50)*19+r;
 const inv=P3.map(z=>Array.from({length:19},(_,j)=>{
   for(let r=0;r<19;r++)if((z*r+j)%19===0)return r;
 }));
 function walk(i,j,c,x,y,k,z,emit){
   if(k>s||k+j-i<s-h)return;
   if(i===j){emit(k,c,x,y,z);return;}
   for(let b=0;b<2;b++){
     const nc=(c+2+2*b)%3,sg=i%2?-1:1;
     walk(i+1,j,nc,x+sg*D[nc][0],y+sg*D[nc][1],k+b,b?(3*z+P2[i])%m:z,emit);
   }
 }
 walk(0,h,0,0,0,0,0,(k,c,x,y,z)=>{
   const a=key(k,c,x,y,z%19);
   if(!I.has(a))I.set(a,[]);
   I.get(a).push(z);
 });
 const v=new Uint32Array(m/19);
 for(let c0=0;c0<3;c0++)walk(h,n,c0,0,0,0,0,(k,c,x,y,z)=>{
   if(c!==0)return;
   const a=I.get(key(s-k,c0,-x,-y,inv[k][z%19]));
   if(!a)return;
   const mul=P3[k];
   for(const t of a)v[(z+mul*t)%m/19]++;
 });
 let hit=0,num=0,lo=Infinity,hi=0,miss=[];
 for(let t=0;t<v.length;t++){
   const a=v[t];hit+=a;
   if(a){num++;lo=Math.min(lo,a);hi=Math.max(hi,a);}
   else if(miss.length<10)miss.push(t);
 }
 return {n,s,d,hit,num,lo,hi,miss};
}
for(const x of [[24,6,2],[24,6,3],[30,12,3],[30,12,4],
                [36,18,5],[36,18,6],[42,24,6]])console.log(census(...x));
~~~
