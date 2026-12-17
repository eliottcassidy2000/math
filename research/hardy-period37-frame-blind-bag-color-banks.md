# Period 37: frame-blind location and the 27 versus 36 color bank

[Heraclitus's calibrated bag decoder](https://github.com/eliottcassidy2000/math/blob/f8b687fee1c2a6eb9227db07d3303b773c71391e/research/heraclitus-period37-quadrilateral-sheet-gauge-location.md#frobenius-exchanges-the-two-perfect-bag-gauges) has two perfect gauges interchanged by Frobenius. Here we drop the name of the gauge **separately at each edge**. For each observed color, record whether the two signs agree. They either both agree and have a common sign, or disagree and have no reported sign. The common sign still recovers signed quadrilateral location from an unordered bag. There is a sharp gap between a fixed bank and a Frobenius-stable fixed bank.

## Exact obstruction

Let g and g' be normalized masks 70844 and 105457, and h=g XOR g'=36685. At edge uv, the disagreement flag is h_u+h_v, i.e. the indicator of the cut of h. Where it vanishes, the common sign is the native sign plus g_u+g_v. This observation is unaffected even by an independent swap of the two gauge names on each edge. Under Frobenius the colors double modulo 171, and the pairs of signs are transported with the two gauges exchanged: the same incidence change is applied to the edge sign and both gauge restrictions, so it cancels. Thus disagreement flags and common signs are equivariant, although neither gauge is fixed. This is an invariant *readout*, not a descent theorem for the underlying object. The shared operation with the [rooted tournament trace code](https://github.com/eliottcassidy2000/math/blob/4a4913a5531c24b8aa9029a97034142a98e39cfb/05-knowledge/results/kaczynski_rooted_fourth_trace_cut_code_20261212.md) is the binary incidence coboundary: the rooted code uses it to derive signed contrasts, while here it controls where a common sign is available.

Fix any bank of colors at which to retain the common sign; the color and the disagreement flag are always reported. Enumerating all 146,880 signed quadrilaterals gives 146,394 plain color bags. With just the additional flags, 126 two-candidate collisions remain, each with distinct colors. A bank separates each pair exactly when it intersects its set of common-sign differences. The distinct singleton sets are exactly the 18 colors in the doubling orbit of 15. The remaining differences are exactly 18 two-element sets in the disjoint doubling orbit of 13: writing c_i=13*2^i mod 171, they are {c_i,c_(i+5)} with indices mod 18. This is a single even cycle because gcd(5,18)=1.

So every bank contains all 18 colors in the first orbit and a vertex cover of the cycle in the second. A disjoint nine-edge matching gives a lower bound of nine for the cover. At equality each adjacent pair along the cycle contains exactly one chosen vertex (sum the 18 edge constraints), so only the two alternating choices attain nine. The two optimal banks, size **27**, are exchanged by Frobenius. If the bank itself must be stable under Frobenius, the second orbit is all or nothing, giving the unique optimum **36**. For a given ambiguous bag after flags, at most **one** adaptive common-sign read suffices and is necessary in the worst case. A bank counts allowed colors, not sign reads per object.

This is the clean-read period-37 auxiliary clock only. It makes no statement about correcting a wrong sign, actual primes, or constructing a shtuka.

## Exact replay (JavaScript)

The finite-field presentation is from the [period-37 nine-bit certificate](https://github.com/eliottcassidy2000/math/blob/35dc82992bdc584e1b274030b123fc946877355f/research/gilbreath-prime-37-sharp-nine-parity-bits-via-missing-cubic-coset.md). The [pencil formula](https://github.com/eliottcassidy2000/math/blob/b2c9d5aa08d2b32ddc49b43bf29a32684c2317f6/research/gilbreath-37-clock-antipodal-color-switches-and-three-42-prisms.md) supplies the two colors on each quotient edge. This replay checks every collision set needed by the proof.
```js
const q=1<<18;
function m(a,b){let c=0;while(b){if(b&1)c^=a;b>>=1;a<<=1;if(a&q)a^=262273}return c}
function M([a,b],[c,d]){let t=m(b,d);return [m(a,c)^m(t,2048),m(a,d)^m(b,c)^t]}
function Pw(u,n){let v=[1,0];while(n){if(n&1)v=M(v,u);u=M(u,u);n>>=1}return v}
const z=[217303,134320], t=Array.from({length:37},(_,i)=>Pw(z,i)[1]), g=Pw([2,0],1533)[0], ix=new Map(Array.from({length:171},(_,i)=>[Pw([g,0],i)[0],i])), C={};
for(let i=1;i<=18;i++)for(let j=i+1;j<=18;j++){let inv=Pw([m(t[i],t[j]),0],q-2)[0];C[i+','+j]=[j-i,i+j].map(k=>ix.get(Pw([m(t[k],inv),0],511)[0]));}
function parity(x){x^=x>>>16;x^=x>>>8;x^=x>>>4;return (0x6996>>(x&15))&1}
const base=new Map(), masks=[70844,105457];
for(let a=1;a<=18;a++)for(let b=a+1;b<=18;b++)for(let c=b+1;c<=18;c++)for(let d=c+1;d<=18;d++)for(let v of [[a,b,c,d],[a,b,d,c],[a,c,b,d]]){
let E=v.map((x,i)=>[x,v[(i+1)%4]].sort((a,b)=>a-b)); let em=E.map(([i,j])=>(1<<(i-1))|(1<<(j-1)));
for(let s=0;s<16;s++){let w=E.map((e,i)=>C[e.join(',')][(s>>i)&1]);let keys=[w.slice().sort((a,b)=>a-b).join(',')];let x=masks.map(g=>w.map((c,i)=>2*c+(((s>>i)&1)^parity(g&em[i]))).sort((a,b)=>a-b).join(','));
let obj={v,s,w,x,em};let k=keys[0];if(!base.has(k))base.set(k,[]);base.get(k).push(obj);}
}

const H=masks[0]^masks[1];
function orbit(c){let a=[c];for(let u=2*c%171;u!==c;u=2*u%171)a.push(u);return a}
const A=orbit(13), B=orbit(15), need=new Set, edges=new Set;
function signature(X){
  return new Map(X.w.map((c,i)=>[c,parity(H&X.em[i]) ? 2 :
    ((X.s>>i)&1)^parity(masks[0]&X.em[i])]));
}
function ck(x){if(!x) throw Error("certificate failed")}
let clean=0, one=0, two=0, n=0;
for(const F of base.values()){
  n+=F.length;
  if(F.length===1)continue;
  ck(F.length===2 && new Set(F[0].w).size===4);
  const [a,b]=F.map(signature), W=F[0].w;
  if(W.some(c=>(a.get(c)===2)!==(b.get(c)===2)))continue;
  clean++;
  const D=W.filter(c=>a.get(c)!==b.get(c));
  if(D.length===1){one++;need.add(D[0]);}
  else {
    ck(D.length===2);two++;
    const v=D.map(c=>A.indexOf(c)).sort((a,b)=>a-b);
    ck(v[0]>=0);edges.add(v.join(","));
  }
}
ck(n===146880 && base.size===146394);
ck(clean===126 && one===108 && two===18);
ck(A.length===18 && B.length===18 && B.every(c=>!A.includes(c)));
ck(need.size===18 && B.every(c=>need.has(c)));
ck(edges.size===18 && A.every((_,i)=>edges.has([i,(i+5)%18].sort((a,b)=>a-b).join(","))));
```
