# Fibonacci blindness: first separating tournament deck modulo any prime

For the [five-vertex pair](https://github.com/eliottcassidy2000/math/commit/63f5fecd30a181a40c35a443b2243ec44906d2ef) and [eight-vertex proper-deck twins](https://github.com/eliottcassidy2000/math/commit/61827544e9b763eea308713a4b5cc96662dce1f2), let \(A_d,B_d\) be their complementary Thue–Morse ordered sums at depth \(d\), with the usual two extra wrapper vertices added after forming the words. The whole indexed path-mask law continues to agree over the integers. Let \(h_d(p)\) be the least induced-card order at which the deck counts differ modulo \(p\). These orders are exact:

| Seed size | Prime | First separating orders |
|---|---|---|
| 5 | \(p\ne2,5\) | \(h_d=4+d\) |
| 5 | \(5\) | \(h_d=4+3d\) |
| 5 | \(2\) | \(4,5,7,11,18,29,47,\ldots\); \(h_{d+2}=h_{d+1}+h_d\) for \(d\ge2\) |
| 8 | odd \(p\) | \(h_d=8+d\) |
| 8 | \(2\) | \(8,14,22,36,58,\ldots\); Fibonacci recurrence from the start |

Thus modulo 2 the first separating card is of order \(\Theta(N^{\log_2\varphi})\) in these explicit pairs of order \(N=s2^d+2\), even though the first separating integer deck is at only \(h_0+d\). This determines more than the divisibility of that first integer layer.

## Mechanism

Work in the weighted free algebra of strong-component words from the [ordered deck dictionary](https://github.com/eliottcassidy2000/math/commit/3f84de0e15c349d15dd3ba834689b2f9a2a5339c). Write \(D(A_d)=1+P\), \(D(B_d)=1+P+\Delta\), and let \(r=\operatorname{ord}(P)\), \(h=\operatorname{ord}(\Delta)>r\). The two new generators satisfy the exact identities
\[
P'=2P+\Delta+P^2+P\Delta,\qquad \Delta'=[\Delta,P].
\]
In odd characteristic \(r\) is unchanged; in characteristic two \(r'=\min(h,2r)\) as long as the two candidates differ. Always \(h'\ge h+r\), with equality if the first forms do not commute.

A convenient exact noncommutativity check is to project onto two named strong letters. If the two leading words have independent occurrence vectors, their two concatenations differ: commuting words are powers of a common word, by cancellation of the shorter prefix. Thus the commutator has a nonzero leading coefficient. Its occurrence vector is the sum of the two source vectors. In the binary regime \(h<2r\) the previous mark becomes the new common leading form, so \((r,h)\mapsto(h,r+h)\), with the corresponding occurrence vectors \((v,w)\mapsto(w,v+w)\). Their determinant stays nonzero and \(h<2r\) persists. This is the Fibonacci transition. The recurrence gives lower bounds in the full algebra and the two-letter projection attains them.

For the five-vertex binary seed start at \((r,h)=(1,4)\). Two squarings put \((r,h)=(4,7)\); retaining only singleton \(x\) and strong four \(Q\), the common leading word is \(x^4\) and the mark has lex-leading word \(x^3Q\). Its pure \(x^4\) seed term commutes away in the first step. Hence the occurrence vectors at the transition are independent. For the eight-vertex binary seed, direct enumeration of its 256 subsets shows that every nonempty card count below order six is even, while a strong six \(H\) has odd count. Keep \(H\) and the full strong \(B\) seed as the two letters; the first forms are \(H,B\) and the Fibonacci regime starts immediately at \((6,8)\).

For the five-vertex seed at 5 the common first form has weight three: it is \(3c+2x^3\) mod 5 with \(c\) the cyclic triple. Keeping \(c,x\), the mark has first form (up to sign) \(x^4-xc-cx\). In the order \(c>x\) the leading words \(c,cx\) have independent occurrence vectors, and the repeated commutator preserves this independence for fixed \(c\). All other odd cases start with an invertible singleton coefficient and use the projection to \(x,Q\) (strong four or the full eight seed). The \(x\)-only summand, if present, disappears at the first commutator and then the singleton/mark occurrence argument continues. Wrappers cannot change the first differing order: every card using either wrapper uses a smaller core deck, whose difference is zero modulo \(p\).

## Exact seed and recursion replay

```js

function perm(a){if(!a.length)return [[]];return a.flatMap((v,i)=>perm(a.filter((_,j)=>j!==i)).map(p=>[v,...p]));}
function deck(G){
 const g=(a,b)=>G[a]>>b&1;
 const D=new Map();
 for(let M=0;M<1<<G.length;M++){const v=G.map((_,i)=>i).filter(i=>M>>i&1), reach=(a,b)=>{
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

function five(extra){return Array.from({length:5},(_,a)=>Array.from({length:5},(_,b)=>b)
 .filter(b=>b!==a&&((Math.min(a,b)===0&&(Math.max(a,b)===4||(extra&&Math.max(a,b)===2)))?a<b:a>b))
 .reduce((m,b)=>m|(1<<b),0));}
const seeds=[ [deck(five(false)),deck(five(true))],
 [deck([30,44,224,212,134,89,19,99]),deck([28,45,224,212,134,89,19,99])] ];
const trim=(A,p)=>new Map([...A].filter(([,n])=>n%p).map(([w,n])=>[w,n%p]));
const ord=(A)=>Math.min(...[...A.keys()].filter(Boolean).map(deg));
function check(sel,p,R,H,letters=null){
 const N=Math.max(...R,...H);p=BigInt(p);
 let [A,B]=seeds[sel].map(a=>trim(letters?new Map([...a].filter(([w])=>!w||w.split("|").every(t=>letters.includes(t)))):a,p));
 for(let d=0;d<H.length;d++){
  const h=Math.min(...[...new Set([...A.keys(),...B.keys()])].filter(w=>(A.get(w)||0n)!==(B.get(w)||0n)).map(deg));
  if(ord(A)!==R[d]||ord(B)!==R[d]||h!==H[d])throw Error([sel,p,d,ord(A),h]);
  if(d<H.length-1)[A,B]=[trim(mul(A,B,N),p),trim(mul(B,A,N),p)];
 }
 console.log(sel,String(p),R,H);
}
check(0,2,[1,2,4,7,11],[4,5,7,11,18],["1:",[...seeds[0][0].keys()].find(w=>w.startsWith("4:")&&!w.includes("|"))]);
const c=[...seeds[0][0].keys()].find(w=>w.startsWith("3:")&&!w.includes("|"));
check(0,5,[3,3,3,3,3],[4,7,10,13,16],["1:",c]);
const B8=[...seeds[1][1].keys()].find(w=>w.startsWith("8:"));
const H6="6:000010010000101";
const r8=ord(trim(seeds[1][0],2n)),r8b=ord(trim(seeds[1][1],2n));
if(r8!==6||r8b!==6)throw Error("eight seed common leading");
check(1,2,[6,8,14,22],[8,14,22,36],[H6,B8]);
```
