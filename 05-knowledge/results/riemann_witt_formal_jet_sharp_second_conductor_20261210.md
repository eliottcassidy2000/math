# The shallowest second Witt probe has conductor \(M-p+1\)

Let \(k=\mathbb F_q\) have characteristic \(p\), let \(M>p\), and take Witt length with \(p^n>M\). A probe is a relative character of the principal units over \(k[[s]]\), observed as its **entire transformed character** under a formal \(M\)-jet. Use the setup of the [optimal two-probe theorem](https://github.com/eliottcassidy2000/math/commit/78f1cc50afbb8f55e70e3b218e120fad70e59b6e).

**Result.** For distinct conductors \(m<M\), a separating pair of exact conductors \(M,m\) exists **if and only if**
\[
                             M-p+1\le m<M.
\]
Every pair of those two conductors is separating exactly when, in addition, \(\gcd(M,m,q-1)=1\). When the gcd is larger, a suitable lower-degree term can still be added to one probe to break the unwanted leading scalings. The deepest unavoidable gap is exact: for every exact-\(M\) character, each coefficient at order \(s^{M-p+1}\) has exactly one higher-jet correction that fixes the character in the last \(p\) tangent coefficients. This is formal Artin–Schreier–Witt geometry, not a claim about an analytic Habiro parameter or the level-11 comparison.

## 1. The last \(p\) tangent coefficients contain exactly one free stabilizer digit

Write \(U_j=1+s^j k[[s]]\). By [local reciprocity and the Schmid–Witt filtration](https://www.numdam.org/item/JTNB_2005__17_2_689_0/), identify relative characters of Swan conductor at most \(j\) with characters of \(U_1/U_{j+1}\) valued in \(\mathbb Z/p^n\). The length assumption allows this full dual at every \(j\le M\). The top quotient \(U_j/U_{j+1}\) is the additive group of \(k\); exact conductor \(j\) means that its character on this quotient is nonzero.

Put \(r_0=M-p\ge1\). Let \(G_r\) be the subgroup of tangent jets congruent to \(s\) mod \(s^{r+1}\); its order is \(q^{M-r}\). For \(f\in G_{r_0}\) and an exact-\(M\) character \(\chi\), the difference \(\chi^f-\chi\) is zero on \(U_{p+1}\). It is also killed by \(p\): the changed-to-original unit lies in \(U_{r_0+1}/U_{M+1}\), whose exponent is \(p\) since \(p(r_0+1)>M\). Thus the orbit is contained in a translate of the dual of \(U_1/(U_{p+1}U_1^p)\), of size \(q^{p-1}\). In the quotient at precision \(p+1\), perfection gives exactly \(q\) distinct \(p\)-th powers, with only the exponent \(p\) available.

On the deeper subgroup \(G_{r_0+1}\), the action on \(\chi\) is free. If \(f(s)=s(1+a s^r+\cdots)\), \(a\ne0\) and \(r>r_0\), the integer \(j=M-r\) belongs to \(\{1,\ldots,p-1\}\). The ratio for the input \(1+b s^j\) is \(1+jab\,s^M\bmod s^{M+1}\), and its top coefficient runs over \(k\), so \(\chi\) cannot be fixed. The deeper group already supplies \(q^{p-1}\) orbit points, making the full \(G_{r_0}\) orbit exactly that size. The stabilizer has order \(q\) and intersects \(G_{r_0+1}\) trivially. Its first-coefficient map is therefore an isomorphism to \((k,+)\), proving the unique correction assertion.

Every character of conductor \(m\le r_0\) is fixed by all of \(G_{r_0}\): any nonconstant ratio from a unit starts at degree at least \(r_0+1\). Such a second probe never breaks this \(q\)-element stabilizer. This is a necessary lower bound for all pairs, not just for a poorly chosen example.

## 2. Which pairs always work?

Now assume \(r_0+1\le m<M\). The first-variation test detects a nontrivial **tangent** jet on at least one member of every pair. If it does not detect it at \(M\), then \(M-r\) is a positive multiple of \(p\), so \(r\le r_0<m\). Also \(m-r\equiv m-M\not\equiv0\bmod p\), because \(m\) lies in the preceding \(p-1\) degrees. Test the input \(1+b s^{m-r}\) against the conductor-\(m\) probe.

If a jet of leading coefficient \(\lambda\) fixes an exact conductor-\(j\) probe, then \(\lambda^j=1\), since the top quotient scales by \(\lambda^j\) and a nonzero additive functional cannot vanish after precomposition by an invertible scalar. For the two probes this leaves \(\lambda\in\mu_M(k)\cap\mu_m(k)\). If the intersection is trivial, the tangent argument proves separation. If it is not, average any exact characters over this common scaling subgroup using division by its prime-to-\(p\) order. Such averaging preserves each nonzero top functional (the subgroup is already trivial on its top quotient), so this produces a pair fixed by a nonidentity scaling. Thus the gcd condition is exactly the condition for **every** pair to work.

## 3. Break leading scalings by choosing a lower term

It remains to show some pair works throughout the allowed conductor interval, even if the gcd is not one. In each case averaging over a scaling subgroup gives an invariant exact character because its top character is fixed by that subgroup.

- If \(p\nmid M-1\), take \(\chi_M\) invariant under \(\mu_M(k)\). Take the second probe as an exact-\(m\) character invariant under \(\mu_M(k)\cap\mu_m(k)\), plus any character of exact conductor \(m-1\). Suppose a jet fixes both, with leading \(\lambda\) in the intersection. Remove this leading scaling. Its tangent part fixes \(\chi_M\), and cannot have a nonzero \(s^2\) coefficient: the input of degree \(M-1\) would then detect it at the top. Thus on \(U_{m-1}/U_{m+1}\) the tangent part acts trivially. In that quotient the invariant summand of the second probe is fixed, but the added top functional of degree \(m-1\) scales by \(\lambda^{m-1}\). So \(\lambda^{m-1}=1\), forcing \(\lambda=1\).
- If \(p\mid M-1\), use as the first probe an exact-\(M\) character invariant under \(\mu_M(k)\), plus a character of exact conductor \(M-1\). Every tangent jet is trivial on \(U_{M-1}/U_{M+1}\): the only possible changed coefficient there has multiplier \(M-1=0\) in \(k\). Thus a jet fixing this first probe must have both \(\lambda^M=1\) and \(\lambda^{M-1}=1\), hence leading coefficient one. Take any exact-\(m\) second probe and use the tangent test.

The allowed lower conductor always satisfies \(m\ge2\), so the subleading probe in the first case exists. This distinction separates unavoidable ramification delay from a scaling ambiguity that can be removed by designing the marks.

## Exact finite control

Over \(\mathbb F_9\) with \(p=3,M=4\), the pair \((4,2)\) sits at the shallowest possible depth but has nontrivial common scaling gcd two. The replay enumerates all \(8\cdot9^3=5832\) jets, using the cyclic unit generators \(1+b s^j\) for \(b\) in a two-element prime-field basis and \(j=1,2,4\). Their product-coordinate map is bijective by successively clearing leading coefficients, including the cube of each degree-one generator in degree three. It obtains stabilizer sizes \(9,9,1,2\) for the chosen top probe alone, its pair with conductor one, its tailored pair with conductor two, and the averaged pair invariant under sign, respectively.

```js
console.log((() => {
const m=4,q=9,mod3=x=>(x%3+3)%3;
const add=(x,y)=>mod3(x%3+y%3)+3*mod3(Math.floor(x/3)+Math.floor(y/3));
const mul=(x,y)=>{
 const a=x%3,b=Math.floor(x/3),c=y%3,d=Math.floor(y/3);
 return mod3(a*c+2*b*d)+3*mod3(a*d+b*c);
};
const one=[1,0,0,0,0],key=v=>v.slice(1).reduce((a,b)=>a*q+b,0);
const mulJet=(f,g)=>{const h=Array(m+1).fill(0);for(let i=0;i<=m;i++)for(let j=0;i+j<=m;j++)h[i+j]=add(h[i+j],mul(f[i],g[j]));return h};
const tags=[[1,1,9],[1,3,9],[2,1,3],[2,3,3],[4,1,3],[4,3,3]];
const sub=(f,j,b)=>{let g=one;for(let i=0;i<j;i++)g=mulJet(g,f);g=g.map(x=>mul(b,x));g[0]=add(g[0],1);return g;};
const jetsBasis=tags.map(([j,b])=>sub([0,1,0,0,0],j,b));
function values(weights){
 const out=new Int8Array(q**m).fill(-1);
 function fill(j,v,w){
  if(j===tags.length){const t=key(v);if(out[t]!==-1)throw Error("dependent generators");out[t]=w%9;return;}
  const g=jetsBasis[j];for(let i=0;i<tags[j][2];i++){fill(j+1,v,w+i*weights[j]);v=mulJet(v,g);}
 }fill(0,one,0);if(out.some(x=>x<0))throw Error("not spanning");return out;
}
function stabilize(weights){
 const vals=weights.map(values);let size=0;
 for(let c=1;c<q;c++)for(let x=0;x<q;x++)for(let y=0;y<q;y++)for(let z=0;z<q;z++){
  const f=[0,c,x,y,z];
  if(tags.every(([j,b],i)=>vals.every((T,k)=>T[key(sub(f,j,b))]===weights[k][i])))size++;
 }
 return size;
}
const hi=[1,0,0,0,3,0],lo=[0,0,3,0,0,0],lower=[3,0,0,0,0,0];
function average(weights){
 const V=values(weights),f=[0,2,0,0,0];
 return tags.map(([j,b],i)=>(5*(weights[i]+V[key(sub(f,j,b))]))%9);
}
const checks=[stabilize([hi]),stabilize([hi,lower]),stabilize([hi,lo]),stabilize([average(hi),average(lo)])];
if(checks[0]<9||checks[1]<9||checks[2]!==1||checks[3]<2)throw Error(checks);
return checks;
})());
```
