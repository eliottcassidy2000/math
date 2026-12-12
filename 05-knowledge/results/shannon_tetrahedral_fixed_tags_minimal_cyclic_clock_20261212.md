# Fixed tags and arbitrarily long required clocks at tetrahedral slope 30

December 12, 2026. The [binary stack classification](https://github.com/eliottcassidy2000/math/commit/d9a8cc42253f57faeef12b852396bbec74d735f7) describes the sharp cutoff-eight tetrahedral packings. [Riemann](https://github.com/eliottcassidy2000/math/commit/c0b8995acce50f6e4347add5421ab9130de97c5b) and [Euler](https://github.com/eliottcassidy2000/math/commit/8f37fce44d33f4b7804f1a12469fa9991fa91578) determined which seam words admit *some* cyclic clock. Here the **three tags are fixed first**; we decide whether they achieve slope 30 and find the least possible clock. In particular there is no universal bound on the number of starts a period must retain.

Let \((a,b,c)\) be primitive integer tags, and assume they distinguish all \(120\) full-core addresses \(T_7\) over the integers. Regard them as four homogeneous weights \((a,b,c,0)\). For each permutation subtract the new fourth weight from the first three and denote the resulting ordered tags again by \((a,b,c)\). For that orientation calculate
\[
 C=2a+b+c,\qquad g=\gcd(a,C).
\]
Reject it unless \(g>0,\ 5\mid g,\ 6\mid C/g\). If these pass, let \(d=g/5\) and set \(t=-b(a/g)^{-1}\bmod6\). This inverse exists. The orientation attains slope 30 exactly when
\[
 t\equiv2d\pmod3.
\]
The minimum number of centers per period for this orientation is \(m=2^{v_2(d)}\), so the least clock period is \(30m\). Take the minimum over all accepted orientations; if none is accepted the fixed tags have slope strictly greater than 30.

## Necessity and sufficiency

The periodic optimum for a fixed tag map comes from the finite forbidden-distance graph ([Fermat's cycle-mean formulation](https://github.com/eliottcassidy2000/math/commit/34a177539b3f31a1d98fce3e5f2ab659fee3d6d3)). Equivalently, if a fixed tag pair of finite sets attains this slope asymptotically, one such periodic start pattern exists: the maximum fraction of start bits on a bi-infinite allowed path is attained by a directed cycle of the finite suffix-state graph. Pull back the periodic pattern by the primitive map \(\pi:\mathbb Z^3\to\mathbb Z\). The pullback is periodic of density \(1/30\) and has distance at least four (a zero-projection conflict would already violate full-core injectivity). By the sharp halo equality, it is a stack. Translation does not change its period lattice or clock; normalize the stack at zero, and permute homogeneous coordinates into the canonical orientation.

Write \(h=y-z,\ f=x-2z\); the coordinates \((f,h,z)\) are unimodular, and \(\pi=af+bh+Cz\). Its kernel \(K\) must preserve the stack \(h=5j,\ f=s_j\bmod6\).
* If \(a=C=0\), \(K\) contains the entire height-zero plane and cannot preserve its single residue modulo six. Otherwise \(h(K)=g\mathbb Z\), because \(\gcd(g,b)=1\). Consequently \(5\mid g\).
* At height zero the \(f\)-coordinates of \(K\) are precisely \((C/g)\mathbb Z\), up to sign, so they preserve a layer iff \(6\mid C/g\).
* A kernel vector of height \(g=5d\) has \(f\equiv t\bmod6\). There is such a vector by the gcd identity; all the others of that height have the same residue. Thus invariance under \(K\) reduces to \(s_{j+d}-s_j=t\bmod6\) for all \(j\).

Write a seam as \(s_{j+1}-s_j=2+3\epsilon_j\) with binary \(\epsilon_j\). The kernel equation holds iff the seam word is \(d\)-periodic and the parity of its ones in a \(d\)-block produces \(t-2d\bmod6\). It is possible exactly when \(t\equiv2d\bmod3\). If \(d\) is odd, a constant seam can realize either parity. If \(d\) is even, \(b\) is odd (primitive tags), hence \(t\) is odd, so the \(d\)-block must contain an odd number of ones. If the least seam period is \(m\mid d\), then \(d/m\) must be odd. The smallest choice is \(m=2^{v_2(d)}\), realized by one 5-seam per block of that length.

The full translation group of a stack whose least seam period is \(m\) consists of integer vectors whose height is a multiple of \(5m\) and whose \(f\)-residue is the corresponding slope increment over those \(m\) layers. Its index is \(5m\cdot6=30m\). It contains \(K\), so because \(\pi\) is surjective the projected start period is exactly this index. Conversely the constructed stack is \(K\)-invariant, projects to an allowed periodic start pattern, and has density \(1/30\). A finite prefix of periodic starts can be placed beyond the core at cost \(30r+O_{\rm tags}(1)\), with the usual fixed slack for signed tags. This proves both directions and the exact minimum clock.

## A family forcing arbitrary powers of two

For any \(m=2^j\), \(j\ge1\), take \(g=5m\), \(b=11\) for odd \(j\) and \(b=13\) for even \(j\), and tags
\[
 (g,b,10g-b).
\]
They are primitive and distinguish \(T_7\): the third tag exceeds seven times the larger of the first two, and the coprime first two have no nonzero relation allowable on that triangle. Their homogeneous weights modulo five have just one repeated pair, the two zeros, so the only possible height axis uses the other two weights. The four oriented versions along this axis have \(g=5m\) (check \(a=\pm g\) and \(C\in g\mathbb Z\)); the canonical orientation satisfies the criterion. Hence every optimal start pattern needs at least \(m\) centers per period, and \(m\) is attainable.

In the canonical orientation use one 5-seam at the end of the \(m\)-block. This gives the literal starts \((2g+5b)i\bmod 30m\), \(0\le i<m\). For \((10,11,89)\) the starts are \(0,15\bmod60\), with gaps 15 and 45. For \((20,13,187)\) the minimum is already four starts per 120-slot period. Conversely \((1,8,64)\) is core-injective but has four distinct homogeneous residues modulo five, so it cannot attain slope 30 with any periodic pattern.

## Replay

The replay checks the orientation test and the literal cyclic packing for powers up to \(2^{12}\), including 163,800 translated addresses. The result concerns this fixed cutoff-eight monomial model.

```js
const mod=(x,m)=>(x%m+m)%m;
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const perms=(a,b=[])=>a.length?a.flatMap((x,i)=>perms(a.filter((_,j)=>j!==i),[...b,x])):[b];
const all=perms([0,1,2,3]);
function oriented(a,b,c){
 const C=2*a+b+c,g=gcd(a,C);
 if(!g||g%5||C/g%6)return null;
 const d=g/5,A=a/g,t=mod(-b*A,6);
 if(mod(t-2*d,3))return null;
 const m=d%2?1:(d&-d);
 return {a,b,c,C,g,d,t,m};
}
function tests(v){const w=[...v,0];return all.map(p=>({p,z:oriented(w[p[0]]-w[p[3]],w[p[1]]-w[p[3]],w[p[2]]-w[p[3]])})).filter(x=>x.z);}

const T=n=>{const r=[];for(let x=0;x<=n;x++)for(let y=0;x+y<=n;y++)for(let z=0;x+y+z<=n;z++)r.push([x,y,z]);return r;};
const dot=(a,b)=>a.reduce((z,x,i)=>z+x*b[i],0), half=T(3),core=T(7);
let checks=0;
for(let j=1;j<=12;j++){
 const m=2**j,g=5*m,b=j%2?11:13,c=10*g-b,v=[g,b,c],Q=30*m;
 const A=tests(v);
 if(A.length!==4||A.some(a=>a.z.m!==m))throw Error('least period '+j);
 if(new Set(core.map(w=>dot(v,w))).size!==120)throw Error('core '+j);
 const ss=new Set();
 for(let q=0;q<m;q++)for(const w of half){
  const t=mod((2*g+5*b)*q+dot(v,w),Q);
  if(ss.has(t))throw Error('collision '+[j,q]);ss.add(t);checks++;
 }
 if(ss.size!==20*m)throw Error('occupied slots');
}
if(tests([1,8,64]).length)throw Error('distinct mod 5');
console.log({checks,families:12,maxPeriod:30*2**12});

```
