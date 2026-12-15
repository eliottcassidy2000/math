# A loop in the fixed eight-plane net has the nontrivial binary character

The [fixed-node witness](https://github.com/eliottcassidy2000/math/blob/1a1e8b7345011406912182e4dd83b092f823034c/research/eight-plane-fixed-node-binary-monodromy-detector.md) identifies an antipodal ordinary node at the parameter [1:1:b²] in the fixed net (b reduces to 3 mod 29). Following [Shannon’s exchanged-neighborhood criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1797361117898779), a modular elimination certifies **all** other singularities in that fiber are isolated. They need not be individually classified: every nonfixed local variation comes in an exchanged pair and dies in the norm quotient. Thus the character on the marked binary plane is nontrivial for an actual loop in the original net.

## Exact projective finiteness certificate

Write Q_i=X_i²+Y_i². Divide each sextic term repeatedly by the monic X_i² in Q_i, using X_i²=Q_i−Y_i² and collecting F=∑Q_i H_i. Say R=H₀+H₁+b²H₂. The remainder vanishes (checked in the reduction below; over characteristic zero the stated plane incidence gives membership in the radical complete-intersection ideal, or the same monic division can be performed exactly there). The fixed residual fiber is cut out in P⁵ by
```
Q₁−Q₀,  Q₂−b²Q₀,  R .
```
Form the twenty 3×3 Jacobian minors of these three equations and restrict the equations and all minors to X₀=0. Modulo 29, the degree-seven span of their monomial multiples has rank **330 out of 330**, the whole degree-seven space in five variables. Thus the projective singularity scheme has no point on X₀=0, even geometrically; all equations and the witness minor of this linear rank lift at the chosen place. Over characteristic zero as well, a positive-dimensional projective singular locus would meet this hyperplane, so the singular locus is finite. The argument does not assume there are no other singularities.

## Exchanged neighborhoods contribute exactly a norm

Choose a small analytic disk in the net through the certified parameter, transverse to the fixed-node discriminant and otherwise in the smooth free locus off its center. This is possible because generic parameters are smooth and free, and the fixed-node branch has nonzero derivative. Use disjoint Milnor neighborhoods of the finitely many singular points, chosen equivariantly; every neighborhood but the fixed one is paired with a different neighborhood. Outside their interiors the family is smooth over the disk with boundary, hence trivial there with an equivariant trivialization (average a horizontal connection over τ). Geometric monodromy can be taken identity there and on collars, and equivariant inside the neighborhoods.

Here is why the other neighborhoods cannot cancel the fixed shear, even if their singularities are worse than nodes. Work with F₂ coefficients. For a local fiber piece U, the correction of a supported monodromy is the map via
```
H²(S) → H²(U) → H²(U,∂U) → H²(S).
```
The middle arrow sends a cocycle c to f*c−c, since f is the identity on the boundary. Replacing c by c+db changes it by the relative coboundary d(f*b−b), so this depends only on the local cohomology class. The global correction is the sum of these extended relative classes, by excision. For τ-invariant x the restrictions on U and τU correspond, and their corrections are τ of one another. Their sum lies in im(1+τ), identically zero on the norm quotient. This argument only needs isolated singularities and trivialization off local balls. It does not require individual Picard–Lefschetz decompositions at the nonfixed singularities.

The fixed ordinary node contributes x↦x+(x,a)a, with a its anti-invariant (−2)-root. Its image in the binary plane is the unique anisotropic (descended) nonzero vector. Thus this loop interchanges the other two lines and realizes the nontrivial Z/2 monodromy character. This goes beyond the exchanged A₂ tests, but does not give the characteristic-zero Hodge residue correspondence.

## Replay of the modular rank

Given SRC equal to the contents of the [pinned instance](https://github.com/hodge-computer/sextics/blob/83fbf5c9a0afe9136ce4f1ed324d085a2c899bd0/data/eight-plane-configuration/instance.rec), evaluate the following function body with REPORT a print function. It checks polynomial division and prints the first full-rank hyperplane certificate; ell=−1 is X₀=0.
```js

const p=29,m=x=>(x%p+p)%p;const iv=Array(p).fill(0);for(let i=1;i<p;i++)for(let j=1;j<p;j++)if(m(i*j)===1)iv[i]=j;
const vars=["X0","X1","X2","Y0","Y1","Y2"];const t=[1,1,9];
function parse(src){const out=new Map;for(let w of src.split("F:")[1].split("\nA:")[0].replace(/\s/g,"").match(/[+-]?[^+-]+/g)){const [u,v]=w.split("/"),c=u.match(/^[+-]?\d+/);const e=vars.map(s=>{let i=u.indexOf(s);return i<0?0: +(u.slice(i+2).match(/^\*\*(\d+)/)?.[1]??1)});put(out,e,m(Number((c?BigInt(c[0]):(u.startsWith("-")?-1n:1n))%29n)*(v?iv[Number(BigInt(v)%29n)]:1)));}return out}
function key(e){return e.join("")} function ex(k){return [...k].map(Number)} function put(M,e,c){const k=key(e),z=m((M.get(k)||0)+c);if(z)M.set(k,z);else M.delete(k)}
function term(i){let e=Array(6).fill(0);e[i]=2;return e}
function add(...L){let M=new Map;for(const [A,q] of L)for(const [k,c] of A)put(M,ex(k),q*c);return M}
function mul(A,B){let M=new Map;for(const [k,c] of A)for(const [l,d] of B){const a=ex(k),b=ex(l);put(M,a.map((u,i)=>u+b[i]),c*d)}return M}
function der(A,i){let M=new Map;for(const [k,c] of A){let e=ex(k),a=e[i];if(a){e[i]--;put(M,e,a*c)}}return M}
function quad(a){let Q=new Map;put(Q,term(a),1);put(Q,term(a+3),1);return Q}
function residual(F){let R=new Map,W=new Map(F),rem=new Map;
while(W.size){let [k,c]=W.entries().next().value,e=ex(k);W.delete(k);const i=e.slice(0,3).findIndex(j=>j>=2);if(i<0){put(rem,e,c);continue;}
e[i]-=2;put(R,e,c*t[i]);e[i+3]+=2;put(W,e,-c);}
if(rem.size)throw [...rem];return R}
const F=parse(SRC), R=residual(F),Q=[add([quad(1),1],[quad(0),-1]),add([quad(2),1],[quad(0),-9])],fs=[...Q,R],a=fs.map(J=>vars.map((_,j)=>der(J,j))), minors=[];
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)for(let k=j+1;k<6;k++){const d=new Map;for(const [u,v,w,c] of [[i,j,k,1],[j,k,i,1],[k,i,j,1],[i,k,j,-1],[j,i,k,-1],[k,j,i,-1]])for(const [e,v0] of mul(mul(a[0][u],a[1][v]),a[2][w]))put(d,ex(e),c*v0);
if(d.size)minors.push(d)}
function mons(n,d){if(n===1)return [[d]];let out=[];for(let i=0;i<=d;i++)for(const z of mons(n-1,d-i))out.push([i,...z]);return out}
function rnk(G,D){let E=mons(5,D),I=new Map(E.map((a,i)=>[key(a),i]));let bases=new Array(E.length),r=0;
for(const A of G){if(!A.size)continue;const terms=[...A].map(([k,c])=>[ex(k),c]);const d=terms[0][0].reduce((x,y)=>x+y);if(d>D)continue;for(const s of mons(5,D-d)){const w=new Uint8Array(E.length);for(const [b,c] of terms)w[I.get(key(b.map((z,j)=>z+s[j])))]=c;
for(let j=0;j<E.length;j++)if(w[j]){if(bases[j]){const u=w[j],v=bases[j];for(let k=j;k<E.length;k++)w[k]=m(w[k]-u*v[k]);}else{const u=iv[w[j]];for(let k=j;k<E.length;k++)w[k]=m(w[k]*u);bases[j]=w;r++;break;}}
if(r===E.length)return[r,E.length]}}
return[r,E.length]}
function restrict(A,ell){let M=new Map;for(const [K,c] of A){let [e,...b]=ex(K);if(e&&ell<0)continue;if(e)b[ell]+=e;put(M,b,c)}return M}
const G=[...fs,...minors];
for(let ell of [-1,0,1,2,3,4]){let T=G.map(A=>restrict(A,ell));for(let D=6;D<=9;D++){let z=rnk(T,D);REPORT({ell,D,z});if(z[0]===z[1])return {ell,D,z};}}

```
