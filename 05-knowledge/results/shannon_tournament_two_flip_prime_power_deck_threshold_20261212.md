# The full prime-power price of moving one marked tournament slot

[The parity two-flip construction](https://github.com/eliottcassidy2000/math/commit/7088e1d882ce08ad48803d3848583704953d64f6) moves a single B module across \(2^j\) A slots. For the eight-vertex seeds its first readable card modulo 2 has size \(8+6\cdot2^j\). The whole precision ladder can be computed exactly, and arbitrary displacements work.

**Theorem for the eight-vertex cube.** Move the unique B by \(L>0\) positions and let \(j=v_2(L)\). The first separating deck modulo \(2^e\) has size
\[
8+\begin{cases}
6\cdot2^{j-e+1}&1\le e\le j+1,\\
4&e=j+2,\\
2&e=j+3,\\
1&e\ge j+4.
\end{cases}
\]
It is independent of the odd part and of any shared prefix and suffix. In particular at fixed \(e\) and \(L=2^j\) the first separating card asymptotically uses the fraction \(3/2^{e+1}\) of the tournament. Over the integers it always uses just 9 vertices.

**General part.** For any distinct strong \(s\)-vertex seeds with all proper decks equal, put \(P=D(A)-1\) and \(r=\operatorname{ord}(P\bmod p)\) in the ordered deck algebra. At displacement \(L\), set \(j=v_p(L)\). For \(1\le e\le j+1\) the first deck differing mod \(p^e\) is
\[
s+r p^{j-e+1}.
\]

## Reduction to the one-generator power

Only the interval through which B is moved changes. Since \(D(B)=D(A)+E\) with \(E=[B]-[A]\), that interval changes by the commutator of \(E\) with \(D(A)^L\). Multiplication by identical prefixes and suffixes cannot alter its first nonzero homogeneous degree, because they have constant coefficient 1. The contribution of a nonzero homogeneous difference of \(D(A)^L-1\) to the commutator cannot vanish: it contains no full \(B\) letter, so appending and prepending \(B\) give disjoint sets of component words, and the \(A\) part never introduces a \(B\) letter. Thus the problem is exactly the first degree of \(D(A)^L-1\bmod p^e\), plus \(s\). As before, adding the wrappers changes no first separating layer.

Write \(L=u p^j\) with \(p\nmid u\). Factoring the power difference leaves a factor with constant term \(u\), a unit modulo \(p^e\), so it suffices to use \(L=p^j\). The coefficient of \(P^k\) is \(\binom{p^j}k\), with valuation \(j-v_p(k)\) for \(1\le k\le p^j\). For instance this follows by pulling out \(p^j/k\) and using that all coefficients of \((1+z)^{p^j-1}\) are units modulo \(p\).

For \(e\le j+1\) only multiples \(k=m k_0\), \(k_0=p^{j-e+1}\), survive. At \(k=k_0\) the scalar has valuation \(e-1\), so the first degree is \(r k_0\), by the nonzero power of the first form modulo \(p\). For \(m>1\) at most \(v_p(m)\) factors of \(P^k\) can be from degrees below \(r\): each such factor costs at least one extra digit. The degree is therefore at least \(r m k_0-(r-1)v_p(m)>r k_0\), because \(v_p(m)\le m-1\). So there can be no cancellation at the minimizing degree.

## The high-precision end

The eight-vertex seed has minimal valuations in nonempty degrees one through six given by \((3,2,2,1,1,0)\), obtained by its exact 256-subset deck. For \(e=j+2,j+3\) set \(b=e-j-1=1,2\). The \(k=1\) term first survives at 4 or 2 respectively. In the \(k\)-th term the seed valuations may sum to at most \(b+v_2(k)\). Each factor of valuation \(t\) has degree at least \(6-2t\), by the table (and trivially when \(t\ge3\)). Thus for \(k\ge2\) the degree is at least \(6k-2(b+v_2(k))\), strictly above the claimed \(k=1\) degree. At \(e\ge j+4\) the singleton in the \(k=1\) term survives, and no higher power can contribute at degree one.

The replay verifies the seed table and direct projected powers at 54 triples of displacement and precision.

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

const [A,B]=seeds[1], empty="", Q=[...B.keys()].find(w=>w.startsWith("8:"));
const E=[...A.keys()].find(w=>w.startsWith("4:")&&A.get(w)%4n===2n&&!w.includes("|"));
if(!E)throw Error("missing degree 4 projection");
const keep=new Set(["1:",E,"6:000010010000101",Q]);
const P=new Map([...A].filter(([w])=>!w||w.split("|").every(c=>keep.has(c))));
function v2(n){let v=0;while(n%2n===0n){n/=2n;v++;}return v;}
const r=Array(9).fill(Infinity);
for(const [w,n] of A)if(w)r[deg(w)]=Math.min(r[deg(w)],v2(n));
if(String(r.slice(1,7))!=="3,2,2,1,1,0")throw Error("valuation table");
let checks=0;
for(let j=0;j<=2;j++)for(let e=1;e<=j+5;e++)for(const u of [1,3,5]){
 const target=e<=j+1?6*2**(j-e+1):e===j+2?4:e===j+3?2:1;
 const mod=2n**BigInt(e), times=(a,b)=>new Map([...mul(a,b,target)].map(([w,n])=>[w,n%mod]).filter(([,n])=>n));
 let H=new Map([[empty,1n]]);for(let i=0;i<u*2**j;i++)H=times(H,P);
 if(Math.min(...[...H.keys()].filter(Boolean).map(deg))!==target)throw Error([j,e,u]);checks++;
}
console.log(checks);
```
