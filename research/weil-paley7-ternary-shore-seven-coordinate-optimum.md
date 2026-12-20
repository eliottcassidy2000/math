# Seven coordinates are necessary and sufficient to read the ternary Fano shore

In the [Paley face-lattice calculation](https://github.com/eliottcassidy2000/math/blob/917a4fa9cfc0036d1732f4a3a5db6546cc833361/research/weil-paley7-face-lattice-smith-six-and-ternary-shore.md), a signed 13-coordinate functional demonstrated the factor-of-three shore charge. There is a sharper, natural representative. Name the two Fano shores 0 and 1, and require a ternary linear functional ℓ on the 35 physical face coordinates that equals 0 on every plane of shore 0 and 1 on every plane of shore 1.

**Exact optimum: seven coordinates, and precisely 15 optimal banks.** Each bank is the seven triples of a plane in shore 1, with coefficient +1 on all seven. It works because two same-shore planes intersect in 1 (or 7 when identical), while opposite-shore planes intersect in 0 or 3. Taking the dot product mod 3 with this Fano plane gives exactly the target shore charge. The opposite named charge has the opposite set of 15 banks. This is a readout of a *Fano plane's shore*, not a seven-read reconstruction of a whole torus or a converse choice.

## Exhaustive lower bound and equality

Encode a report vector on the 30 labelled Fano planes with two disjoint 30-bit masks for its residues 1 and 2. A coefficient +1 produces its coordinate-membership column, and −1 swaps the residue masks. Addition uses the disjoint residual cases of the two bits. List every signed choice on at most three distinct coordinates with its complete report vector. There are 54,811 patterns, and 50,891 distinct report vectors. To decide whether any bank has at most six nonzeros, split it into two such choices. No report in the dictionary has its target complement also in the dictionary. This remains valid if we allow overlapping choices in the test, since overlapping choices can only lower the actual support size. To classify size seven, enumerate every four-coordinate choice on one side and retrieve all short choices with its complementary report vector. Deduplicate the unions, retaining signs. All 15 solutions are precisely the predicted plane indicators. Permutation of the arbitrary labels does not affect the test.

In particular the minimal ternary shore observer is itself a Fano plane, not an arbitrary additive summary of the word. No implication about the original-prime Gilbreath wall or the global elliptic problem follows.

```js
const T=[];for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)for(let k=j+1;k<7;k++)T.push([i,j,k].join());
const idx=new Map(T.map((x,i)=>[x,i]));
const msk=(a,b,c)=>1n<<BigInt(idx.get([a,b,c].sort((x,y)=>x-y).join()));
const pc=x=>{let n=0;while(x){x&=x-1n;n++;}return n;};
const F=new Set(),V=new Set();
const A=(i,j)=>[1,2,4].includes((j-i+7)%7);
function perms(P,U){
 if(U.length){for(const x of U)perms(P.concat(x),U.filter(y=>x!==y));return;}
 let f=0n,v=0n;
 for(let i=0;i<7;i++)f|=msk(P[i],P[(i+1)%7],P[(i+3)%7]);
 for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)for(let k=j+1;k<7;k++)
  if(A(P[i],P[j])===A(P[j],P[k])&&A(P[j],P[k])===A(P[k],P[i]))v|=msk(i,j,k);
 F.add(f);V.add(v);
}
perms([],[0,1,2,3,4,5,6]);
const L=[...F],G=L.map((x,i)=>L.flatMap((y,j)=>i!==j&&(x&y)===0n?[j]:[]));
const c=Array(30).fill(-1),Q=[0];c[0]=0;
for(let k=0;k<Q.length;k++)for(const j of G[Q[k]]){if(c[j]===c[Q[k]])throw Error("bipartite");if(c[j]===-1){c[j]=1-c[Q[k]];Q.push(j);}}
if(Q.length!==30 || c.filter(x=>!x).length!==15 || G.some(r=>r.length!==8))throw Error("shores");
const M=c.flatMap((x,i)=>x?[]:[G[i].reduce((z,j)=>z|(1n<<BigInt(j)),0n)]);
const MT=c.flatMap((x,i)=>!x?[]:[G[i].reduce((z,j)=>z|(1n<<BigInt(j)),0n)]);
const piv=new Map();for(let x of M)while(x){const j=x.toString(2).length;if(piv.has(j))x^=piv.get(j);else{piv.set(j,x);break;}}
if(piv.size!==4||new Set(M).size!==15||new Set(MT).size!==15||M.includes(0n)||MT.includes(0n))throw Error("linear labels");
const unions=new Set();
for(let i=0;i<30;i++)for(let j=i+1;j<30;j++){
 const n=pc(L[i]&L[j]);
 if(c[i]===c[j]?n!==1:n!==0&&n!==3)throw Error("intersection");
 if(!n){const w=L[i]|L[j];if(unions.has(w))throw Error("not unique");unions.add(w);}
}
if(V.size!==120||unions.size!==120||[...V].some(x=>!unions.has(x)))throw Error("words");

const C=T.map((_,j)=>{let a=0;for(let i=0;i<30;i++)if(L[i]>>BigInt(j)&1n)a|=1<<i;return [a,0];});
const target=[c.reduce((q,v,i)=>q|(v?1<<i:0),0)],add=(x,y)=>{const [a,b]=x,[c,d]=y;return [(a&~(c|d))|(c&~(a|b))|(b&d),(b&~(c|d))|(d&~(a|b))|(a&c)];};
const neg=x=>[x[1],x[0]],key=x=>x.join();

const D=new Map();function gen(i,n,S,R,fn){if(!n){fn(S,R);return;}for(let j=i;j<=35-n;j++)for(let t of [1,-1])gen(j+1,n-1,add(S,t===1?C[j]:neg(C[j])),R.concat([[j,t]]),fn);}
for(let i=0;i<=3;i++)gen(0,i,[0,0],[],(S,R)=>{const k=key(S);if(!D.has(k))D.set(k,[]);D.get(k).push(R);});
if(D.size!==50891)throw Error("dictionary size");
for(const k of D.keys()){const S=k.split(",").map(Number);if(D.has(key(add(target,neg(S)))))throw Error("six-coordinate bank");}
const X=new Map();
gen(0,4,[0,0],[],(S,R)=>{const Y=D.get(key(add(target,neg(S))));if(Y)for(const H of Y){const sel=R.concat(H).sort((a,b)=>a[0]-b[0]);if(sel.length!==7||sel.some((x,i)=>i&&x[0]===sel[i-1][0]))throw Error("nonminimal");X.set(sel.map(x=>x.join(":")).join(";"),sel);}});
const sol=[...X.values()].map(r=>[r.every(x=>x[1]===1),r.reduce((w,[i])=>w|(1n<<BigInt(i)),0n)]);
if(X.size!==15||!sol.every(([pos,w])=>pos&&c[L.indexOf(w)]===1))throw Error("equality cases");

```
