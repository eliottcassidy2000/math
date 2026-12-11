# Erdős #11: a six-core phase discount takes the exceptional density below 10^(-3295)

**Proved quantitative bound.** The density of exceptions relative to the odd integers is less than \(10^{-3295}\), using the same verified finite inputs as the [previous \(10^{-2345}\) estimate](erdos11_closed_wieferich_core_erdos_20261211.md). The gain comes from charging a new Wieferich row only for the part of its exponent phase that the known core has not killed. The [pointwise problem](https://conjectures.io/problems/erdos11-erdos-11) remains open; no individual exceptions are ruled out by this bound.

## 1. Fixed inputs

Use \(B=6.7\cdot10^{15}\) and the [Dorais–Klyve search](https://cs.uwaterloo.ca/journals/JIS/VOL14/Klyve/klyve3.html), which leaves only the two known Wieferich primes 1093 and 3511 below \(B\). Use [Shannon's six-row computation](shannon_erdos11_wieferich_cover_core_20261211.md) with exponent moduli
\[
\mathcal M=(6,20,21,156,364,1755),\qquad L=49140 .
\]
The rows of moduli 20 and 21 always meet in one class mod 420. The maximal combined coverage is \(13348/L\). The other ordinary rows have total width at most \(0.046637867960+0.0007<\epsilon=0.047340\), from the finite subtotal and elementary order tail in the preceding bound. These are unconditional exponent widths, not random activation probabilities.

In any concrete pattern, fill a blank among the six core rows by an arbitrary active class. This only makes coverage easier. Let \(D\) be the six-row survivor set and \(\rho=\mu(D)\ge\rho_0=35792/L\). All ordinary rows outside the six can kill at most \(\epsilon\) of the whole exponent space. Therefore if the full bank covers almost everywhere, the unknown Wieferich rows must kill at least \(R=\rho-\epsilon>0\) of the whole space inside \(D\). This statement also holds when the bank is infinite, by countable subadditivity. The known density identity from the previous note transfers an upper bound on the Haar zero event to the density of actual odd failures.

## 2. Exact phase cap and the joint normalization

For an order \(t\), let \(I(t)=\{m\in\mathcal M:\gcd(m,t)=1\}\). On every phase \(x=a\bmod t\), each row from \(I(t)\) retains its original modulus after the substitution \(x=a+ty\). The union of these unavoidable rows is smallest when all their phases align.

To see the minimization directly, work on the CRT product of the relevant prime-power coordinates. Fix all coordinates but one. Each row that reaches this fiber restricts the remaining coordinate to one coset of prescribed size, or to the whole coordinate. Recenter those cosets at zero: they become nested, so their union has the largest individual size, the smallest possible. This operation does not increase total union size. Iterate over coordinates. Thus the aligned multiples attain the minimum. Put
\[
u_t=\frac1L\#\{0\le y<L: m\nmid y\text{ for every }m\in I(t)\}.
\]
For every phase \(a\bmod t\), its intersection with \(D\) has absolute measure at most \(u_t/t\).

There is a second cap that must be coupled to the global six-row loss. Let
\[
d_t=\sum_{m\in\mathcal M\setminus I(t)}\frac1m
       -\frac1{420}\,1_{\{20,21\}\not\subseteq I(t)}.
\]
This upper bounds the additional coverage of the rows omitted from \(I(t)\), beyond the \(I(t)\)-union. If both 20 and 21 are omitted, subtract their forced common part from their omitted union. If just one is omitted, subtract its forced intersection with the retained one. This remains valid with any additional overlaps. Consequently the \(I(t)\)-union has global mass at least \(1-\rho-d_t\). Because all its moduli are coprime to \(t\), its combined density is exactly the same inside every phase modulo \(t\). The cap becomes
\[
\mu(D\cap(a+t\widehat{\mathbb Z}))\le \frac1t\min(u_t,\rho+d_t). \tag{1}
\]

Normalize the still-required mass by \(h_0=\rho_0-\epsilon\). For \(\rho\ge\rho_0\),
\[
\frac{h_0}{\rho-\epsilon}\min(u_t,\rho+d_t)
 \le \min(u_t,\rho_0+d_t)=v_t . \tag{2}
\]
The two branches are separately nonincreasing: the constant numerator has an increasing denominator, and \((\rho+d_t)/(\rho-\epsilon)=1+(d_t+\epsilon)/(\rho-\epsilon)\). Here \(d_t\ge0\). This is the joint step. Assuming maximal core coverage and separately taking a phase cap from an unrelated core configuration would not justify (2). For instance \(v_t=35792/L\) when \(\gcd(t,L)=1\), \(v_t=1\) when \(\gcd(t,L)=6\), and \(v_{388}=46772/L\).

## 3. Distinct-prime bound

Condition on all choices at the six core primes, including the deterministic filling of blanks. For an unknown Wieferich prime \(p>B\) of order \(t\), write \(A_p\) for its activation indicator, with probability \(t/p^2\). If active, let \(C_p\) be its chosen exponent phase. Set
\[
Y_p=\frac{h_0}{\rho-\epsilon}\,A_p\mu(D\cap C_p)
\]
with value zero if inactive. These are conditionally independent, and (1)–(2) give \(Y_p\le v_t/t\). A fixed exponent is killed with probability \(p^{-2}\), so
\[
\mathbb EY_p=\frac{h_0\rho}{(\rho-\epsilon)p^2}\le \frac{\rho_0}{p^2}.
\]
The last ratio decreases with \(\rho\) and attains the bound at \(\rho_0\). A full cover forces \(\sum_pY_p\ge h_0>h=0.681\).

As in the preceding estimate, at most \(\lfloor(\varphi(t)+1)/105\rfloor\) unknown primes can occupy a given order \(t\): their squares divide \(\Phi_t(2)\), whose binary logarithm is less than \(\varphi(t)+2\), whereas \(B^2>2^{105}\). Take that many slots of capacity \(v_t/t\) and sort descending. Write \(s_j\) for the sum of the first \(j\) slots, with \(s_0=0\). At each step of a distinct-prime selection, the remaining weight on the cover event is at least \(h-s_j\). Thus the ordered 201st distinct product sum is at least \(\prod_{j<201}(h-s_j)\) there, and its expectation is at most \((\rho_0\sum_{p>B}p^{-2})^{201}\).

An elementary prime-tail count is useful here. For integer \(Y\ge B\), the product of primes in \((Y,2Y]\) divides \(\binom{2Y}{Y}<2^{2Y}\). Hence their inverse-square sum is at most \(2/(Y\log_2Y)\). Sum over \(Y=2^kB\) to get \(\sum_{p>B}p^{-2}\le4/(B\log_2B)<8/(105B)\), since \(B^2>2^{105}\).

The largest 201 slots all come from orders \(t\le1000\); the 201st has order 388 and weight strictly above \(1/1000\). With upward rounding to \(10^{-15}\), \(s_{200}=0.679426869279617\) and \(s_{201}=0.681879990804904\). The resulting bound, uniform over all six-row choices, is
\[
(8\rho_0/(105B))^{201}\Big/\prod_{j<201}(h-s_j)\ <\ 10^{-3295}.
\]
The uniformity allows the conditioning to be dropped.

## 4. Integer replay

~~~javascript
const L=49140, C=[6,20,21,156,364,1755];
const M=10n**15n, B=6700000000000000n, h=681n*M/1000n;
const ck=b=>{if(!b)throw Error("certificate failed")};
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b]; return a};
const tab=new Map();
function vNumerator(t) {
  const g=gcd(t,L);
  if(tab.has(g)) return tab.get(g);
  const I=C.filter(m=>gcd(m,g)===1);
  let u=0;
  for(let k=0;k<2**I.length;k++) {
    let d=1,z=1;
    for(let j=0;j<I.length;j++) if(k>>j&1) {
      d=d*I[j]/gcd(d,I[j]); z=-z;
    }
    u+=z*L/d;
  }
  let v=35792+C.filter(m=>gcd(m,g)>1).reduce((a,m)=>a+L/m,0);
  if(gcd(g,20)>1 || gcd(g,21)>1) v-=L/420;
  const s=Math.min(u,v); tab.set(g,s); return s;
}
const N=1000, phi=Array.from({length:N+1},(_,t)=>t);
for(let p=2;p<=N;p++) if(phi[p]===p)
  for(let t=p;t<=N;t+=p) phi[t]-=phi[t]/p;
const slots=[];
for(let t=2;t<=N;t++) {
  const d=BigInt(t*L), w=(M*BigInt(vNumerator(t))+d-1n)/d;
  for(let j=0;j<Math.floor((phi[t]+1)/105);j++) slots.push([w,t]);
}
slots.sort(([u,a],[v,b])=>u>v ? -1 : u<v ? 1 : a-b);
ck(B>2n**52n && B*B>2n**105n);
ck(35792n*1000000n>49140n*(47340n+681000n));
ck(slots[200][1]===388 && slots[200][0]*BigInt(N)>M+BigInt(N));
let part=0n, den=1n;
for(let j=0;j<201;j++) {
  ck(part<h); den*=h-part;
  part+=slots[j][0];
}
ck(part===681879990804904n);
ck((M*8n*35792n)**201n*10n**3295n<(105n*B*49140n)**201n*den);
~~~

The last displayed slot check includes a rounding margin: omitted orders have true capacity at most \(1/1001\), so none displaces one of the first 201 even with upward rounding. A useful next step is to bound multiple phases on the *same survivor set* instead of maximizing (2) independently for each order. The [distinct-prime multi-probe certificate](erdos11_conditional_probe_collision_erdos_20261211.md) retains that additional information.
