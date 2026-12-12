# The first visible deck of a tournament Thue–Morse pair

Lagrange's [indexed-mask cube](https://github.com/eliottcassidy2000/math/commit/63f5fecd30a181a40c35a443b2243ec44906d2ef) has a four-card deck that detects every individual flip but reports only total Hamming weight. Its deck blindness can be arbitrarily deep, even if every smaller deck is read jointly with the entire indexed mask law.

**Theorem.** In that cube on \(5\cdot 2^d+2\) vertices there are two strong, nonisomorphic tournaments, at opposite bit words, whose induced decks agree through order \(d+3\) but disagree at \(d+4\). One specific \(d+4\) card differs in multiplicity by \(C_d=5^d2^{\binom d2}\); this number is the gcd of all the differences at that degree. Common padding extends the result to every cube with at least \(2^d\) slots. The gap concerns this concrete pair; it need not be the maximum blindness in the full cube.

## Ordered-sum algebra

A tournament is a unique word in its strong components, listed in the order of the condensation. Use the free associative algebra over \(\mathbb Z\) on strong tournament classes, including the singleton letter \(x\), with weight equal to the vertex count. Write \(D(G)=\sum_{S\subseteq V(G)}[G[S]]\), with the empty word for the empty set. If every vertex of \(G\) points to every vertex of \(H\), then \(D(G\to H)=D(G)D(H)\): this follows by independently choosing the two parts of \(S\). There is no commutativity imposed.

Use the two five-vertex seeds \(A,B\) of the cube. Both deck series start with \(1+5x\); they agree up to order three and their degree-four difference is \(\delta=Q+x^4-xc-cx\), where \(c\) is the cyclic triple and \(Q\) is the unique strong four-vertex class. In particular the coefficient of \(Q\) is one. These small seed facts are also checked below.

Set \(U_0=D(A)\), \(V_0=D(B)\), \(U_{j+1}=U_jV_j\), \(V_{j+1}=V_jU_j\). These are the two complementary Thue–Morse words in ordered-sum slots. With \(\Delta_j=U_j-V_j\), one gets the exact identity
\[
\Delta_{j+1}=[\Delta_j,V_j],\qquad V_j=1+(5\cdot2^j)x+\text{terms of weight }\ge2.
\]
The constant cancels. In weight \(4+j\) the new difference, inductively, is \(C_j\) times \(j\) iterations of \(z\mapsto zx-xz\) on \(\delta\), with no differences of lower weight. The card \(Qx^j\), a strong four followed by \(j\) singletons, has coefficient \(C_j\): it only comes from \(Q\), always multiplied on the right. This simultaneously proves nonvanishing and the gcd assertion. For example \(AB\) versus \(BA\) already defeats all four-card counts, and \(ABBA\) versus \(BAAB\) defeats all five-card counts. The same leading difference survives multiplication by an identical prefix or suffix, since the constant term of its deck is one.

To make the result strong, add the two wrapper vertices from the original cube. For a subset including either wrapper, its isomorphism class is a deterministic construction from its core card and its selected wrappers. A card of order at most \(4+d\) including a wrapper sees only strictly lower core orders, already equal. Thus the entire first difference is unchanged, not just the coefficient of \(Qx^d\). The original substitution argument keeps the entire indexed mask law equal for the wrapped pair; its two unique extreme scores recover the core slots. Common padding uses additional identical slots in both words.

## Precision and gluing

For a prime \(p\), every degree-\(4+d\) difference is invisible modulo \(p^b\) exactly when
\[
 b\le d\,v_p(5)+\binom d2v_p(2).
\]
It is the ordered mixed layer, not a pair of separate deck marginals, that controls this read. The arithmetic loss here has a simple source: each new gluing commutator must consume one singleton from a block twice the previous length. This is a finite model of an integral transport obstruction, not a claim about an absolute arithmetic shtuka.

## Exact replay

The seed decks are enumerated by subsets and canonical strong-component words. Polynomial multiplication directly checks all degrees through the first difference and the distinguished coefficient for depths 0 to 6.

```js

function perm(a){if(!a.length)return [[]];return a.flatMap((v,i)=>perm(a.filter((_,j)=>j!==i)).map(p=>[v,...p]));}
function deck(extra){
 const g=(a,b)=> (Math.min(a,b)===0&&(Math.max(a,b)===4 || (extra&&Math.max(a,b)===2)))?a<b:a>b;
 const D=new Map();
 for(let M=0;M<32;M++){const v=[0,1,2,3,4].filter(i=>M>>i&1), reach=(a,b)=>{
 let S=new Set([a]);for(const i of S)for(const j of v)if(i!==j&&g(i,j))S.add(j);return S.has(b);
 };
 let rem=[...v], w=[];
 while(rem.length){
  let s=rem.find(a=>rem.every(b=>reach(a,b)));let comp=rem.filter(b=>reach(b,s));
  let key=perm(comp).map(p=>p.flatMap((a,i)=>p.slice(i+1).map(b=>+g(a,b))).join("")).sort()[0];
  w.push(comp.length+":"+key);
  rem=rem.filter(x=>!comp.includes(x));
 }
 const k=w.join("|");D.set(k,(D.get(k)||0n)+1n);
 }return D;
}
function deg(w){return w?w.split("|").reduce((s,t)=>s+Number(t[0]),0):0;}
function mul(a,b,N){const c=new Map;for(const [u,x] of a)for(const [v,y] of b){if(deg(u)+deg(v)>N)continue;const w=[u,v].filter(Boolean).join("|");c.set(w,(c.get(w)||0n)+x*y);}return c;}
const baseA=deck(false),baseB=deck(true), keys=new Set([...baseA.keys(),...baseB.keys()]);
const Q=[...keys].find(k=>/^4:[01]+$/.test(k)&&baseA.get(k)!==baseB.get(k));
if((baseA.get(Q)||0n)-(baseB.get(Q)||0n)!==1n)throw Error("seed");
let A=baseA,B=baseB,C=1n;
for(let d=0;d<=6;d++){
 const union=new Set([...A.keys(),...B.keys()]), get=(a,k)=>a.get(k)||0n;
 const S=[...union].filter(k=>get(A,k)!==get(B,k)).sort((a,b)=>deg(a)-deg(b));
 const read=[Q,...Array(d).fill("1:")].join("|");
 if(deg(S[0])!==4+d||get(A,read)-get(B,read)!==C)throw Error("layer "+d);
 console.log(d,5*2**d+2,4+d,String(C),A.size);
 [A,B]=[mul(A,B,10),mul(B,A,10)];C*=5n*2n**BigInt(d);
}
```
