# A 974-slot marked valuation quotient for the full S-unit bypass table

December 10, 2026. The [marked modular calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796877429221829) found that actual ring reduction needs modulus at least 1559 to reproduce the full partial multiplication table of the 99 S-unit states over \(\mathbb Z[1/30]\). Keep only the needed operation and predicate instead: a sign and one linear valuation read.

## Exact quotient

For \(u\in\{\pm2^a3^b5^c\}\), write \(\epsilon(u)=0,1\) for its sign bit. The group map
\[
 Q(u)=\bigl(\epsilon(u),\,v_2(u)+115v_3(u)+64v_5(u)\bmod487\bigr)
 \quad\text{into } C_2\times C_{487}
\]
is injective on the catalogue \(E=\{u:1-u\text{ is also an S-unit}\}\). For every \(x,y\in E\),
\[
 Q(x)+Q(y)\in Q(E)\quad\Longleftrightarrow\quad xy\in E.
\]
The 9,801 ordered pairs give exactly 2,040 defined and 7,761 undefined products, all correctly read. The whole group has 974 elements; this is smaller than the 1,558 multiplicative slots of the first exact residue field. It does not act as ring reduction: it preserves the parallel multiplicative addresses *and* the retained unary catalogue, rather than attempting to read addition in general. Differences within a normalized block are still read because \(a-b\) is a unit exactly when \(a/b\in E\); the inversion of a catalogue element belongs to the catalogue.

Among quotients consisting of sign and a linear valuation character modulo a **prime** \(q\), \(487\) is minimal. The admissible valuation coefficients at that prime, projectively normalized, are exactly
\[
 (1,115,64),\qquad (1,356,428),\qquad (1,408,182).
\]
There is no claim here about optimality among all finite groups or arbitrary composite valuation characters.

## Proof of the quotient test and optimum in its class

Work in \(C_2\times\mathbb Z^3\) and identify \(E\) with its exponent vectors. Mark as bad every difference of distinct labels and every \(x+y-z\) such that \(x,y,z\in E\) and \(x+y\notin E\). Then a group homomorphism preserves exactly the marked table if and only if its kernel is disjoint from these bad vectors. For example, if a product is defined, its image already equals the image of the correct label by homomorphism; catalogue injectivity forbids any other interpretation. Every undefined product must avoid the entire catalogue. This proves both implications with no loss at chart overlaps.

The sign register kills all sign-one bad vectors as candidates for the kernel. For the sign-zero bad vectors, modulo \(q\) each bad vector rules out a projective line of possible coefficient triples, or every triple when it reduces to zero. Thus the optimum is a projective avoidance test, not a search over multiplication tables. Sizes below 99 rule out \(q<50\) immediately. The complete [von Känel–Matschke catalogue](https://bmatschke.github.io/solving-classical-diophantine-equations/) and the following exact replay check the remaining prime range.

```js
const tuples=[[1,1],[1,2],[1,3],[1,4],[1,5],[1,8],[1,9],[1,15],
 [1,24],[1,80],[2,3],[2,25],[3,5],[3,125],[4,5],[5,27],[9,16]];
function exponent(a,b) {
  const z=[Math.sign(a)===-1?1:0];
  for(const p of [2,3,5]){
    let e=0;
    while(a%p===0){a/=p;e++;}
    while(b%p===0){b/=p;e--;}
    z.push(e);
  }
  return z;
}
const enc=x=>x.join(",");
const raw=tuples.flatMap(([a,b])=>{const c=a+b;
 return [[a,c],[b,c],[c,a],[c,b],[-a,b],[-b,a]];});
const E=[...new Map(raw.map(([a,b])=>{
 const x=exponent(a,b);return [enc(x),x];})).values()];
const key=new Set(E.map(enc)), bad=new Map();
const diff=(x,y)=>[x[0]^y[0],x[1]-y[1],x[2]-y[2],x[3]-y[3]];
const sum=(x,y)=>[x[0]^y[0],x[1]+y[1],x[2]+y[2],x[3]+y[3]];
for(let i=0;i<E.length;i++){
 for(let j=i+1;j<E.length;j++){const d=diff(E[i],E[j]);bad.set(enc(d),d);}
 for(let j=i;j<E.length;j++){const xy=sum(E[i],E[j]);
  if(!key.has(enc(xy)))for(const z of E){const d=diff(xy,z);bad.set(enc(d),d);}
 }
}
const first = (V)=>{
const mod=(a,q)=>(a%q+q)%q;
const isP=(p)=>{for(let i=2;i*i<=p;i++)if(p%i===0)return false;return p>1;};
const vv=V.filter(v=>v[0]===0).map(v=>v.slice(1));const hits=[];
for(let q=50;q<=487;q++){if(!isP(q))continue;
const inv=[0,1];for(let a=2;a<q;a++)inv[a]=q-Math.floor(q/a)*inv[q%a]%q;
const c=vv.map(x=>x.map(y=>mod(y,q)));if(c.some(y=>y.every(x=>x===0)))continue;
const Z=c.filter(x=>x[2]===0),L=c.filter(x=>x[2]!==0);
if(Z.length===0)hits.push([q,0,0,1]);
if(!Z.some(([,y])=>y===0)){const b=new Set(L.map(([,y,z])=>mod(-y*inv[z],q)));
  for(let k=0;k<q;k++)if(!b.has(k))hits.push([q,0,1,k]);}
if(!Z.some(([x,y])=>x===0&&y===0)){
const a0=new Set(Z.filter(([,y])=>y!==0).map(([x,y])=>mod(-x*inv[y],q)));
const W=L.map(([x,y,z])=>[mod(-x*inv[z],q),mod(-y*inv[z],q)]);
for(let a=0;a<q;a++){if(a0.has(a))continue;
  const seen=new Uint8Array(q);let left=q;
  for(const [x,y] of W){const u=(x+a*y)%q;if(!seen[u]){seen[u]=1;if(--left===0)break;}}
  if(left)for(let b=0;b<q;b++)if(!seen[b])hits.push([q,1,a,b]);}}
if(hits.length)break;
}return hits;};
console.log(first([...bad.values()]));
// [[487,1,115,64],[487,1,356,428],[487,1,408,182]]
```

This establishes a concrete distinction between a quotient of the ring and a quotient of the needed relational information. The latter can be strictly smaller without changing any normalized block or bypass decision.
