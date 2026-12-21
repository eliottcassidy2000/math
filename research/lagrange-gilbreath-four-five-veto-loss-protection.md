# Protect eight sites against four lost vetoes, ten against five

This continues [Gauss's two- and three-loss protection counts](https://github.com/eliottcassidy2000/math/blob/0fac64eec1b3a0da362a3f8821286c2f9721e9e1/research/gauss-gilbreath-protected-mod-five-vetoes-three-erasures.md) and the [unanchored wheel concept](https://github.com/eliottcassidy2000/abstract-structures/blob/cddc82af41df3d90f5a4efa8be0ed2d84247a434/abstract-concepts/gilbreath-wheel-optimum-and-admissible-opposite-apex-tapes.md). The setting is the full mod-15 wheel for the seven depth-10 panels, with no supplied residues. All mod-3 vetoes and the chosen protected mod-5 vetoes are trusted. Every other indexed position is still checked mod 5 unless its check is lost.

| Allowed losses among unprotected sites | Distinct bad zero sets | Inclusion-minimal sets | Minimum protected sites | Optimal banks |
|---:|---:|---:|---:|---:|
|4|227|33|8|8|
|5|736|48|10|190|

An eight-site witness for four losses is
    8837, 8839, 8863, 1551619, 1551623, 1551647, 1551793, 1551887.
A ten-site witness for five is
    8779, 8803, 8807, 8863, 1551619, 1551623, 1551647, 1551677, 1551793, 1551887.
Those integers label prime-list indices only; the verifier never uses their magnitudes as endpoints.

The enumeration retains the entire zero set of each bad tape/start pair, including the initial site if it fails mod 5. Any protection bank must hit each zero set of size at most the allowed loss count, and conversely this condition excludes all bad tapes. Repeated sets and supersets do not matter. For the covering enumeration, branch on an unhit set: every successful bank must choose one of its sites. Disjoint currently unhit sets give a lower bound on additional choices, and the remaining search is exhaustive. No fixed-phase or folded promises enter. This is *not* the companion [mixed-failure model](https://github.com/eliottcassidy2000/math/blob/54b930e7c7d89ad61d22e3a35364fd6759021862/research/lagrange-gilbreath-one-protected-veto-can-fail.md), in which one protected check may also fail.

~~~js

const specs=[[10,8933],[10,8951],[30,1446829],[30,1446889],[30,1446901],[30,1552079],[30,1552121]];
const N=1552121,com=new Uint8Array(N+1);
for(let i=2;i*i<=N;i++)if(!com[i])for(let j=i*i;j<=N;j+=i)com[j]=1;
const P=[];for(let i=3;i<=N;i+=2)if(!com[i])P.push(i);

function collect(){
const out=[];
for(const [d,p] of specs){
 let i=P.indexOf(p),S=P.slice(i-d-22,i+1), B=S.slice(1).map((x,j)=>{let y=(x-S[j])/2,b=1+4*Math.floor((y-1)/4);return b+(b%2!==y%2?1:0)});
 const rows=Array.from({length:S.length},()=>new Int32Array(S.length));let best=5,num=0,example=[],path=[],edges=new Map();
 function dfs(l,r,s,k){
 if(l===B.length){if(rows[l][l-1]<2)return;const key=path.filter(Boolean).join(',');edges.set(key,(edges.get(key)??0)+1);return;}
 for(let a=B[l];a<=B[l]+2;a+=2){const u=(r+2*a)%3,v=(s+2*a)%5;let n=k+(v===0);if(!u||n>best)continue;path[l+1]=v?0:S[l+1];let w=rows[l+1],h=rows[l];w[0]=a;for(let j=1;j<=l;j++)w[j]=Math.abs(w[j-1]-h[j-1]);dfs(l+1,u,v,n);}
 }
 for(let r of [1,2])for(let s=0;s<5;s++){path[0]=s?0:S[0];dfs(0,r,s,+(s===0));}
 out.push([p,[...edges]]);}
return out;}

function minsets(E){const seen=new Set,by=[];for(const row of E)seen.add(row);
 for(const key of seen)by.push(key.split(",").map(Number));
 by.sort((a,b)=>a.length-b.length);
 const V=[...new Set(by.flat())].sort((a,b)=>a-b), I=new Map(V.map((v,i)=>[v,1n<<BigInt(i)])), mins=[];
 for(const a of by){const x=a.reduce((m,v)=>m|I.get(v),0n);if(!mins.some(y=>(x&y)===y))mins.push(x);}
 return {V,mins};}
const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n};
function solve(H,V){
 const bit=V.map((_,i)=>1n<<BigInt(i)), seen=new Set; let best=V.length+1, banks=new Set,visits=0;
 function rec(E,A,n){
  if(n>best)return;visits++;
  if(!E.length){if(n<best){best=n;banks.clear();}banks.add(A);return;}
  if(n===best||seen.has(A))return;seen.add(A);
  let cover=0n,k=0; for(const x of E)if(!(x&cover)){cover|=x;k++;}
  if(n+k>best)return;
  const row=E[0];
  for(let x=row;x;x&=x-1n){const b=x&(-x);rec(E.filter(y=>!(y&b)),A|b,n+1);}
 }
 rec(H,0n,0);
 return {best,number:banks.size,visits,examples:[...banks].slice(0,6).map(b=>V.filter((_,i)=>b&bit[i]))};
}
const M=collect();
for(const [e,sets,hits,best,number] of [[4,227,33,8,8],[5,736,48,10,190]]){
 const S=M.flatMap(([p,X])=>X.map(([s])=>s).filter(s=>s.split(",").length<=e));
 const {V,mins}=minsets(S), r=solve(mins,V);
 if(new Set(S).size!==sets||mins.length!==hits||r.best!==best||r.number!==number)
   throw Error([e,sets,hits,r.best,r.number]);
 console.log(e,r);
}
~~~

The exact increase of one then two protected sites is an empirical property of this seven-panel family, not a general asymptotic or a theorem about the leading Gilbreath column.
