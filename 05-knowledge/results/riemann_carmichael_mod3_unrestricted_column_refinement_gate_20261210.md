# A mod-3 gate for arbitrary Carmichael column refinements

2026-12-10. A [finite padding bank can miss every exponent in a progression](https://github.com/eliottcassidy2000/math/commit/684b38f47c2e84df56566bb4dfb786d10638783e) even if it offers finitely many prescribed splits. Here a different obstruction survives **arbitrarily many incoming primes, arbitrary splits, and unbounded padding**, provided the exchange refunds all released factors of 3 and the other retained debits have neutral unit product. It separates the previously certified 13 and 19 seed branches. This is a restriction on a family of switches, not a proof of Carmichael's conjecture.

For a nonzero rational \(x\), define \(u_3(x)\) as its 3-adic unit residue: remove \(3^{v_3(x)}\) and reduce modulo 3. This multiplicative map takes values \(\{+1,-1\}\), and tracks a unit sign separately from the valuation. Keep \(\varphi(m)=2^{a(m)}D\) with \(m,D\) odd. Applying the unit map to Euler's product gives the exact parity
\[
 (-1)^{a(m)} u_3(D)
 =\prod_{p\mid m}u_3(p-1)\,
   (-1)^{\sum_{q\mid m,\ q\equiv-1\ (3)}(v_q(m)-1)}.
\]
The prime 3 contributes the unit predecessor sign \(-1\) if selected, with no sign from its self-power. A prime with \(3\nmid p-1\) contributes predecessor sign \(+1\), because then \(p-1\equiv1\bmod3\). In a fixed odd-part fiber, an odd grade jump therefore requires a change in the combined sign. This sign uses actual labels, powers, and the unit at 3; a valuation-only summary does not in general detect it.

## Entire-column removal, with all 3 refunded

Suppose an exchange removes any set \(O\) of whole odd-prime columns (not including 3), keeps 3 selected, and adjusts powers on retained primes. It inserts any set \(I\) of new labels. Require that all the 3-valuation released by removing \(O\) is credited to the retained 3-power. No retained label is lost, so its predecessor is unchanged. Thus no incoming \(p\) can have \(3\mid p-1\): the 3-row is already balanced and none of the incoming labels is 3. New labels may have arbitrary powers.

If \(\Delta E_q=v_q(m')-v_q(m)\) for each odd \(q\equiv-1\bmod3\), the parity of the grade shift is exactly
\[
 (-1)^{a(m')-a(m)}
 = \prod_{p\in O}u_3(p-1)\;
 (-1)^{\sum_{q\equiv-1(3)}\left[(v_q(m')-1)_+-(v_q(m)-1)_+\right]}.
\]
For example, when removing columns \(p^e\) with \(p\equiv1\bmod3\), changing retained powers only on primes \(\equiv1\bmod3\) or on 3, and introducing new labels only to exponent one, the second sign is \(+1\). This is a neutral padding class: the number and size of padding primes, the old exponent sizes, and the incoming exponent split are unrestricted. More generally newly selected exponents are allowed when their combined negative self-power parity is even, and the same test includes padding on negative rows whose exponent changes cancel in parity.

* **Removing \(13^e\)** in that neutral class can never raise the grade by one, at any exponent \(e\): its predecessor unit is \(u_3(12)=+1\).
* **Removing \(19^e\)** in the same class allows only odd jumps: its predecessor unit is \(u_3(18)=-1\). This is an actual distinction, not merely an unresolved local test: \(3\cdot19^2\cdot31^2\longrightarrow27\cdot31\cdot2357\) has totient ratio 2 and refunds both factors of 3 from \(19-1\). Its new prime satisfies \(2357-1=4\cdot19\cdot31\).
* The 13 obstruction disappears if the refund gate is opened: \(13^2\longrightarrow313\) also has totient ratio 2, because the new prime's predecessor absorbs the old factor of 3 instead of refunding it.

These two labels were already forced in complementary branches of the [missing-next-grade closure](riemann_carmichael_7_row_fan_and_support_bound_20261210.md). A search restricted to neutral padding and complete 3-refund need not try any refinements of the 13 column for the first gap. An algorithm may accumulate the one-bit unit charge on a separator, but the identity does not replace the positive row-balance test. In particular, nothing here excludes a mixed move that spends 3, changes the parity of a negative row, or removes several columns of differing unit signs.

## Exact replay

Verify the sign equation over all odd inputs below 100,000 and check attainable grade jumps for changes to the 3-mark, a 3-bearing predecessor, or a negative self-power. The obstruction itself is the finite-character argument above, not the numerical bound.

```js
function unit3(x){while(x%3===0)x/=3;return x%3===2?1:0;}
function odd(x){while(x%2===0)x/=2;return x;}
function fac(n){const r=[];for(let p=2;p*p<=n;p++)if(n%p===0){let e=0;while(n%p===0){n/=p;e++;}r.push([p,e]);}if(n>1)r.push([n,1]);return r;}
function check(n){
 let phi=1, self=0,marks=0;
 const f=fac(n);
 for(const [p,e] of f){phi*=p**(e-1)*(p-1);if(p%3===2)self^=(e-1)%2;marks^=unit3(p-1);}
 const d=odd(phi);let w=0;for(let x=phi;x%2===0;x/=2)w++;
 if((w%2)!==(unit3(d)^self^marks))throw Error(n);
 return {phi,d,w, self,marks};
}
for(let n=1;n<100000;n+=2)check(n);
const a=[[1,3],[9,21],[11,25],[13**2,313]].map(([n,m])=>[n,m,check(n),check(m)]);
if(a.some(([, ,x,y])=>x.d!==y.d||y.w!==x.w+1))throw Error("witness");
let witness;
for(let q=7;q<300;q+=6){
 const p=1+4*19*q;if(fac(q).length===1&&fac(q)[0][1]===1&&fac(p).length===1&&fac(p)[0][1]===1){witness=[q,p];break;}
}
const [q,p]=witness, n=3*19**2*q*q, m=27*q*p;
if(check(m).phi!==2*check(n).phi)throw Error("19 neutral witness");
console.log("50,000 odd totients checked; lifts:",a,"19 refunded lift:",[q,p,n,m]);
```
