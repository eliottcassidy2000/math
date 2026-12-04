# The 23-path comparison row: 20 million, exact congruence mixing, and its limit

This extends the [three-million certificate](../chanpak_23_comparison_row_20261204/README.md) without changing its comparison-row equation. **Finite theorem:** for every prime \(23\le p\le20,000,000\), both \(p\) and \(7p\) are realizable by exterior transitive padding of a 23-path core and at most two vertex additions or a single arc flip. **Infinite theorem:** every fixed mask on one of the four 23-path cores realizes all odd residue classes modulo every even modulus, with explicit limiting densities over binary flanks. Neither statement proves that the absolute targets continue to be covered.

## 1. Finite extension

The replay independently scans the 248 profiles through height 140 million. Reflection exchanges the two arbitrary addresses, so 126 distinct representatives after this symmetry give the same union of heights. The inclusive prime cap gives \(1,270,599\) primes, of which one comparison row gives \(1,270,574\) primes, \(1,270,597\) septuples, and both for \(1,270,572\) primes. The two septuple misses are still \(7\cdot431\) and \(7\cdot2126303\); the earlier patches cover them. The six new prime misses have the following two-addition certificates, all from six-core code 24. The notation \(Q\) is the first incoming mask, \(q\) the second, and \(x,y\) the left and right binary addresses.

| \(p\) | \(Q\) | \(q\) | \(x\) | \(y\) |
|---:|---:|---:|---:|---:|
| 5,365,253 | 1 | 29 | 10,090 | 0 |
| 6,569,183 | 1 | 65 | 50,905 | 0 |
| 8,808,269 | 1 | 9 | 0 | 11,264 |
| 8,823,359 | 1 | 112 | 30,960 | 0 |
| 13,790,563 | 1 | 4 | 0 | 16,337 |
| 15,995,723 | 2 | 80 | 39,968 | 0 |

All six were checked by counting paths via the physical apex split, rather than solely substituting in the polynomial profile. The proof of completeness of the scan is the same nonnegative-term bound in the three-million note. Zero-slope axes have counts divisible by 23 and cannot supply new primes or septuples except the named \(p=23\) case, already covered.

## 2. A common suffix can fill the congruence grid

Use the inversion statistic \(F\) and the one-apex count
\[
 H=K+Zxy+Lx+Ry+23(F(x)+F(y))+a[x\text{ odd}]+b[y\text{ odd}].
\]
The statistic \(F\) is even by its recurrence. For any \(m\ge1\), use the state \((n\bmod 2m,F(n)/2\bmod m)\), and let a fair binary bit drive an update by appending the bit. Each target has exactly two incoming states for its prescribed bit (dictated by the target parity), with unique old second coordinate for each old first coordinate. So its Markov operator is doubly stochastic.

To see positivity of a fixed power, set \(v=v_2(2m)\), and choose \(D\ge2\) with \(2^D\equiv1\) modulo the odd part of \(m\). Take binary blocks of the same width \(\ell=2v+D+3\) with low occupied bit \(v\), the second bit at either \(v+1\) or \(v+1+D\), and all others zero. As integers their residues and the residues of their width-\(\ell\) reversals agree modulo \(2m\). Both start with zero. The digit recurrence gives for a suffix \(b\)
\[
 F(2^\ell n+b)
 =F(n)+n(2^\ell-1-\mathrm{rev}_{\ell}(b))+F(b)+[n\text{ odd}][b<2^{\ell-1}].
\]
For the two blocks the difference in \(F(b)\) is \(2^D-2\) up to sign modulo \(2m\), from the two-one gap weights \(2\) and \(2^D\). Therefore the address residue is unchanged by the choice and the two second-coordinate results differ by the unit \(2^{D-1}-1\bmod m\), independently of the prefix. This is a unit at the odd part because it is congruent to \(-1/2\) there, and at the 2-part because it is odd. Run \(m-1\) such blocks. The number of choices of the first block can be any residue modulo \(m\) while the address residue is the same. Finally take a common fixed-width suffix of length \(j\) with \(2^j\ge2m\), choosing its integer value to land on the prescribed address residue. Its contribution differs only by the old \(F/2\), so the second coordinate can be chosen as well. This yields all \(2m^2\) states at a common finite time from every initial prefix. The doubly stochastic transfer converges to uniform by positive-power mixing.

## 3. An exact limiting density, including the distinguished modulus 23

Take two independently uniform binary suffixes of length tending to infinity after any fixed prefixes. Each of their residue states tends to the uniform joint law above. For \(23\nmid m\), fixing \(x,y\bmod2m\) and using the freely uniform \(F(x)/2\) gives \((H-1)/2\) uniform modulo \(m\).

If \(23\mid m\), fixing both addresses leaves this target uniformly distributed in its residue class modulo 23. To find the first digit, fix the two parities \(e,f\). The residues of \(x,y\) modulo 23 are then still independent and uniform. Since \(Z=272\) or 296 is a unit modulo 23, the substitution
\[
 Zxy+Lx+Ry=Z(x+R/Z)(y+L/Z)-LR/Z
\]
gives a product of independent uniform field elements after translation. A product has 45 preimages at zero and 22 at any nonzero value. For \(w\bmod m\), let \(k_w\) be the number, between zero and four, of parity pairs with
\[
 w\equiv (K-1+ae+bf-LR/Z)/2 \pmod{23}.
\]
Then the limiting probability of \((H-1)/2\equiv w\bmod m\) is exactly
\[
 \frac1m\left(\frac{22}{23}+\frac{k_w}{4}\right).
\]
Across the 248 profiles the multiset of nonempty spike multiplicities is \(4\) for four profiles, \(2+1+1\) for twenty, and \(1+1+1+1\) for 224. This formula explains the special role of the 23-path coefficient: it does not create a missing congruence class, but it does leave an exact nonuniform first digit mod 23. Given any finite list of congruences, this theorem still only governs relative locations modulo the common modulus. It supplies neither an all-prime proof nor eventual exact inverse coverage.

## Replay

Save the code below as a Node script in this directory. It loads the earlier exact comparison-row routines from the linked repository note (no network access), checks the six certificates, and independently searches the extended range.

```js
"use strict";
const fs=require("node:fs"),path=require("node:path");
const original=fs.readFileSync(path.join(__dirname,"../chanpak_23_comparison_row_20261204/README.md"),"utf8").split("\x60\x60\x60js\n")[1].split("\n\x60\x60\x60")[0];
new Function("require",original.slice(0,original.indexOf("const twice="))+"\nconst next=[[5365253,1,29,10090,0],[6569183,1,65,50905,0],[8808269,1,9,0,11264],[8823359,1,112,30960,0],[13790563,1,4,0,16337],[15995723,2,80,39968,0]];\nfor(const [p,Q,q,x,y] of next)assert.equal(exactTwo(24,Q,q,x,y),p);\nconsole.log(\"Verified all six new physical two-apex counts.\");\n")(require);
new Function("require",original.split("const profiles=records();")[0]+"\nconst profiles=records();const max=20000000,X=7*max;\nconst prime=new Uint8Array(max+1);prime.fill(1,2);\nfor(let p=2;p*p<=max;p++)if(prime[p])for(let q=p*p;q<=max;q+=p)prime[q]=0;\nconst hit=new Uint8Array(max+1);\nconst F=new Int32Array(1+Math.floor(X/23));\nfor(let n=2;n<F.length;n++){let h=n>>1;F[n]=F[h]+(n&1?0:h+(h&1));}\nfunction mark(n){\n if(n<=max&&prime[n])hit[n]|=1;\n if(n%7===0&&prime[n/7])hit[n/7]|=2;\n}\nconst seen=new Set();\nfor(const {K,z,L,R,a,b} of profiles){\n const key=[K,z,L,R,a,b].join(),cc=[K,z,R,L,b,a].join();if(seen.has(key)||seen.has(cc))continue;seen.add(key);\n mark(K);\n if(L>0)for(let x=1,l=Math.floor((X-K)/L);x<=l;x++)mark(K+L*x+23*F[x]+a*(x&1));\n if(R>0)for(let y=1,l=Math.floor((X-K)/R);y<=l;y++)mark(K+R*y+23*F[y]+b*(y&1));\n for(let x=1,l=Math.floor((X-K-R)/(z+L));x<=l;x++){\n  const base=K+L*x+23*F[x]+a*(x&1),d=R+z*x,ymax=Math.floor((X-base)/d);\n  for(let y=1;y<=ymax;y++){\n   const n=base+d*y+23*F[y]+b*(y&1);if(n<=X)mark(n);\n  }\n }\n}\nhit[23]|=1;\nlet totals=[0,0,0,0],missing=[];\nfor(let p=23;p<=max;p++)if(prime[p]){\n totals[0]++;totals[1]+=hit[p]&1;totals[2]+=hit[p]>>1;totals[3]+=+(hit[p]===3);\n if(!(hit[p]&1))missing.push(p);if(!(hit[p]&2))missing.push(7*p);\n}\nassert.deepEqual(totals,[1270599,1270574,1270597,1270572]);\nconsole.log({totals,missing,profilesAfterReflection:seen.size});\n")(require);

```
