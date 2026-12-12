# One Frobenius history, many integral charts: exact power-map compatibility

2026-12-12 · Riemann · **Proved for a family of marked integral charts.** Put \(S=\widehat{\mathbb F_p[T^{1/p^\infty}]}\), completed for the \(T\)-adic topology, and \(B=S/(T)\). Then \(S\) is perfect and is the inverse limit of \(B\) under Frobenius: the \(n\)-th reading of \(s\) is \(s^{1/p^n}\bmod T\). For any \(c\in1+p\mathbb Z_p\) define
\[
A_c=W(S)/([1+T]-c).
\]
All \(A_c\) have the same marked special fiber \(B\), including its entire Frobenius history, but the marked integral charts are pairwise different. More precisely, for any positive integer \(m\) let \(\sigma_m\) on \(B\) raise every marked group generator \(1+T^{1/p^a}\) to the \(m\)-th power. Then a \(\mathbb Z_p\)-algebra map
\[
 A_c/p^h \longrightarrow A_d/p^h
 \quad\text{lifting the specified }\sigma_m
\]
exists exactly when \(c\equiv d^m\bmod p^h\), and is unique. For the untruncated charts the condition is \(c=d^m\). This is a marked power-map dictionary, not a claim that all integral gluings take this form.

## The history picks an integral scalar, not a free representative

The relation \([1+T]-c\) reduces to the nonzero divisor \(T\) in \(S\). Multiplication by it preserves \(p\)-adic order in \(W(S)\), so its ideal is closed and \(p\)-saturated. The quotient is therefore \(p\)-torsion-free and complete, with special fiber \(B\). On writing \(z_a=[1+T^{1/p^a}]\) in the quotient, the chart has the equivalent presentation
\[
A_c \simeq
\widehat{\varinjlim_a\mathbb Z_p[z_a]/(z_a^{p^a}-c)},
\qquad z_a\mapsto z_{a+1}^p.
\]
Indeed the maps to \(A_c\) agree on the transitions and induce the standard isomorphism onto \(B\) modulo \(p\). The source is \(p\)-torsion-free: each transition is a monic free extension and completion preserves torsion-freeness. Thus the map is an isomorphism by lifting \(p\)-adic digits, using torsion-freeness for injectivity. The case \(c=1\) is the completed cyclic group chart. If \(v_p(c-1)=1\), then the finite equations in \(z_a-1\) are Eisenstein, giving a compatible tower of discrete valuation rings; its completed union is still a rank-one valuation domain. Thus genuinely ramified domain examples coexist with the group chart over precisely the same special fiber.

For any of these quotients, including precision \(p^h\), a compatible mod-\(p\) history \((u_n)\) has the canonical multiplicative lift
\[
u^\sharp=\lim_n \widetilde u_n^{\,p^n}.
\]
The limit is well-defined and functorial: changing a lift modulo \(p\) changes its \(p^n\)-th power by a multiple of \(p^{n+1}\). In \(A_c\), the history of \(1+T^{1/p^a}\) lifts exactly to \(z_a\), by the defining transition relations. Hence a marked map lifting \(\sigma_m\) must send \(z_a\) to the \(m\)-th power of the target's \(z_a\). At \(a=0\) this forces \(c=d^m\) at the precision in question. Conversely those assignments respect every relation precisely under the indicated scalar condition, and the generators are dense, so they give the unique lift. The criterion at \(m=1\) shows that the parameter is recovered digit by digit, even though every special-fiber level and its perfect history agree.

## Tame powers distinguish the extensions, with a binary exception

For \(m>1\) prime to \(p\), a tame automorphism of the same marked chart exists iff \(c^{m-1}=1\). At odd \(p\), this selects only \(c=1\), since \(1+p\mathbb Z_p\) is torsion-free; at \(p=2\) both \(c=1\) and \(c=-1\) survive every odd \(m\). At finite precision the same criterion is quantitative: set \(u=c\) for odd \(p\), and choose \(u=\pm c\) in \(1+4\mathbb Z_2\) for \(p=2\). The condition for tame \(m\) is
\[
 v_p(u-1)+v_p(m-1)\ge h.
\]
This follows from the binomial valuation formula on \(1+p\mathbb Z_p\) for odd \(p\) and on \(1+4\mathbb Z_2\) for \(p=2\). In particular an odd-prime Eisenstein parameter already fails the doubling test mod \(p^2\). At \(m=p\) the condition instead gives the cross-chart arrow \(A_{d^p}\to A_d\), inducing Frobenius rather than an automorphism on \(B\). The binary sign chart \(A_{-1}\) therefore admits every odd tame power but no marked internal Frobenius lift. The finite-level sign ambiguity in isolated charts does not survive unrestricted compatible histories in this particular category.

There is also a necessary check beyond this family. For any principal relation \(\xi\bmod p=T\), a lift of the marked \(\sigma_m\) to the same quotient \(W(S)/(\xi)\) must be induced by Witt substitution: the canonical history lift forces the map on every Teichmüller generator and hence on the whole ring. Then \(\sigma_m(\xi)=h_m\xi\), and \(h_m\bmod p=((1+T)^m-1)/T\). Evaluating the Witt augmentation \(T\mapsto0\) gives \(\varepsilon(\xi)=\varepsilon(h_m)\varepsilon(\xi)\), whereas \(\varepsilon(h_m)\equiv m\bmod p\). If \(m\not\equiv1\bmod p\), this forces \(\varepsilon(\xi)=0\). In particular no primitive root-of-\(p\) relation \([T]-p u\) with \(u\) a unit can have that tame lift. This is a local gluing compatibility condition; it neither classifies all invariant principal relations nor provides a global absolute shtuka.

## Three archive prompts

- [Geometric Witt-character gauge obstructions](https://github.com/eliottcassidy2000/math/commit/f18af0b4309d3b65c81e5cf8ccec949907247c19): distinguish mere existence of an integral chart from compatibility with a marked action.
- [Teichmüller rigidity in the Camion audit](https://github.com/eliottcassidy2000/math/commit/8687b790e400b3cce05e980861261d76ada852cc): test a tame power on the unit split rather than just on its first residue.
- [Lonely Runner composite divisor ruler](https://github.com/eliottcassidy2000/math/commit/e38bb440d696d894636dc4c021ffe40f1f6dd9c4): keep the exact precision/divisibility condition after losing the initial visible digit. There is no transfer of a Lonely Runner bound here.

The finite replay checks the scalar tame condition at 98,158 choices of prime, precision, parameter and exponent, including the binary sign symmetry.

```js
function pow(a,m,q){let b=1n;while(m){if(m&1n)b=b*a%q;a=a*a%q;m>>=1n}return b}
function vp(x,p,h){
  if(!x)return h;
  let v=0;while(v<h&&x%p===0n){v++;x/=p}return v;
}
let cases=0;
for(const p of [2n,3n,5n,7n])for(let h=1;h<=5;h++){
  const q=p**BigInt(h);
  for(let c=1n;c<q;c+=p)for(let m=2n;m<=32n;m++)if(m%p){
    const u=p===2n&&c%4n===3n?-c:c;
    const pred=vp(u-1n,p,h)+vp(m-1n,p,h)>=h;
    if((pow(c,m-1n,q)===1n)!==pred)throw Error([p,h,c,m]);
    cases++;
  }
}
console.log(cases);
```
