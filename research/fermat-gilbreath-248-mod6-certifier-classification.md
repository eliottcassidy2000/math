# Four minimum-modulus guard checks, and the best two-check decoder

On the [combined 248-gap envelope](https://github.com/eliottcassidy2000/math/blob/74f8cc3e64fa3a05bb5c98dd1fe438aa1a4079ec/research/gilbreath_248_guard_combined_envelope_additive_price_20261215.md), [Shannon](https://github.com/eliottcassidy2000/math/blob/12fc27b4227dedf90da38d60351ba219e3588aa3/research/gilbreath_248_guard_modulus_six_certifies_without_exact_pins.md) and [Fermat](https://github.com/eliottcassidy2000/math/blob/1eb67ff9e22fe800e66c31cb4ec1fe791b88da14/research/fermat-gilbreath-248-sharp-six-residue-guard-check.md) independently found the minimum residue modulus six. Here is the **complete classification when nuisance coefficients are killed mod 6**, not just a minimum-modulus example.

Use deficits in units of four at (+16,+17,+40,+41,+42,+98), with alphabet sizes (2,2,7,6,7,2). A projected tuple is *universally safe* when every remaining allowed nuisance choice passes the original 143-cell guard. Exactly 876 of 2352 tuples are universally safe; the other 1476 have at least one actual jointly admissible failure in the synthetic envelope. For a valid reference check, the centered zero fiber can contain only universally safe tuples.

There are **32 coefficient vectors** mod 6 whose zero fibers are universally safe. They have exactly **four distinct zero fibers**, each of 294 projected tuples, eight coefficient vectors per fiber. Representatives are
```
(1,0,0,3,0,1)
(0,1,0,3,0,1)
(1,0,0,3,3,1)
(0,1,0,3,3,1)
```
Thus the deeper residual can retain the parity of +41 alone or of +41 together with +42. The latter may accept a lower +41 that the former rejects, without falsely certifying a bad completion.

Among two valid reference checks, allowing any joint six-by-six residue decoder rather than just accepting either zero, exactly **630** of the 2352 projected tuples can be certified at the optimum. The first and fourth representative attain this, as do the second and third. A joint output is safe exactly when no potentially failing projected tuple gives that same output. The four zero fibers together cover 630 tuples as well, but two *joint* reads already reach that size; blindly OR-ing their zero tests certifies only 504 for the best pair. Therefore the second modular read can contribute useful nonzero information.

All counts weight distinct projected tuples once, not primes or different raw completions. This is a classification of modular observers supported on the six critical deficits, not of raw integer weighted sums or general nuisance-sensitive modular probes.

## Replay (JavaScript)

The source heights are re-sieved, and a shared-input multi-valued diagram gives the exact existential failure predicate. Condition the six marked sites, branch existentially over all other inputs, then enumerate linear probes and joint output fibers.
```js
const result=(()=>{
const p=[];
for(let n=191904001;n<=191919001;n+=2){
 let d=3;while(d*d<=n&&n%d)d+=2;if(d*d>n)p.push(n);
}
const A=p.indexOf(191913031),L=-80,H=120,D=72;
if(p[A-1]!==191912783)throw Error("anchor");
const a=p.map((x,i)=>i?x-p[i-1]:0);
for(let t=2;t<=172;t++)for(let j=a.length-1;j>=t;j--)a[j]=Math.abs(a[j]-a[j-1]);
const x=a.slice(A+L,A+H+1);
if(x.filter(h=>h>4).length!==31)throw Error("hot slots");

function solve(x,L,H,D,enableUp,enableDown,fixed=[],wide=[]){
 const max=Math.max(...x),N=x.length,E=Array(max+1),V=Array(max+1).fill(N), M=Array.from({length:max+1},(_,i)=>i), T=new Map, F=new Map, B=new Map;
 const choices=x.map((h,i)=>fixed.includes(i+L)?[h]:h===0||h===4?[h,4-h,...(enableUp.includes(i+L)?[8]:[])]:h>4&&enableDown?(wide.includes(i+L)?Array.from({length:1+Math.floor(h/4)},(_,j)=>h-4*j):[h,h-4]):[h]);
 function mk(i,A){if(A.every(v=>v===A[0]))return A[0];const k=i+":"+A.join();if(T.has(k))return T.get(k);if(T.size>400000)throw Error("node cap at "+i);const j=E.length;E.push(A);V.push(i);M.push(Math.max(...A.map(a=>M[a])));T.set(k,j);return j;}
 function op(a,b,mode){if(a===b)return mode?a:0;if(a>b)[a,b]=[b,a];if(b<=max)return mode?a|b:Math.abs(a-b);const C=mode?B:F,k=a+":"+b;if(C.has(k))return C.get(k);
  const i=Math.min(V[a],V[b]);const q=mk(i,choices[i].map((_,j)=>op(V[a]===i?E[a][j]:a,V[b]===i?E[b][j]:b,mode)));C.set(k,q);return q;}
 const P=new Map;function hot(a){if(a<=max)return +(a>4);if(P.has(a))return P.get(a);const z=mk(V[a],E[a].map(hot));P.set(a,z);return z;}
 let row=choices.map((A,i)=>mk(i,A)),fail=0;const g=j=>j>=0&&j<=65?63:j>=96&&j<=97?3:j>=104&&j<=108?4:0, last=Array(N).fill(0),bad=[];
 for(let d=0;d<=D;d++){
  for(let j=L+d;j<=H;j++){const i=j-L,a=row[i];if(M[a]>4){last[i]=d+1;if(d>=g(j)&&d<=Math.max(g(j),g(j-1))){bad.push([j,d,M[a]]);fail=op(fail,hot(a),1);}}}
  if(d<D)for(let i=N-1;i>d;i--)row[i]=op(row[i],row[i-1],0);
 }
 if(last.includes(D+1))throw Error("depth insufficient "+D);
 const C=new Map;
 function ms(a){if(a<=max)return a?[0n]:[];if(C.has(a))return C.get(a);const i=V[a],z=1n<<BigInt(i);let A=[];
 for(let j=0;j<E[a].length;j++)for(let w of ms(E[a][j])){if(j)w|=z;if(A.some(y=>(w&y)===y))continue;A=A.filter(y=>(w&y)!==w);A.push(w);}C.set(a,A);return A;}
 const pos=m=>choices.flatMap((_,i)=>m>>BigInt(i)&1n?[i+L]:[]);
 const supports=[]; const runs=[];for(let i=0;i<N;i++)if(last[i]){const j=i+L,v=last[i],r=runs.at(-1);if(r&&r[1]===j-1){r[1]=j;r[2]=Math.max(r[2],v);}else runs.push([j,j,v]);}
 const c=[0];for(let j=1;j<=runs.length;j++){let m=0,best=Infinity;for(let i=j-1;i>=0;i--){m=Math.max(m,runs[i][2]);best=Math.min(best,c[i]+runs[j-1][1]-runs[i][0]+1+m);}c.push(best);}
 const sites=[16,17,40,41,42,98], dim=sites.map(j=>choices[j-L].length);
 const count=dim.reduce((a,b)=>a*b,1);
 const words=Array.from({length:count},(_,t)=>dim.map(d=>{const z=t%d;t=(t-z)/d;return z;}));
 const memo=new Map();
 function exists(a,w){if(a<=max)return Boolean(a);if(memo.has(a))return memo.get(a);
 const i=sites.indexOf(V[a]+L), ans=i<0?E[a].some(z=>exists(z,w)):exists(E[a][w[i]],w);
 memo.set(a,ans);return ans;}
 const failWords=words.filter(w=>{memo.clear();return exists(fail,w);});
 return {words,failWords};

}
const up=[4,5,20,21,22,23,28,30,31,37,44,46,48,50,51,52,53,54,58,60,61],wide=[40,41,42];
const {words,failWords}=solve(x,L,H,D,up,true,[],wide),m=6;
const dot=(u,v)=>u.reduce((a,z,i)=>a+z*v[i],0)%m;
const allW=Array.from({length:m**6},(_,t)=>Array.from({length:6},()=>{const z=t%m;t=(t-z)/m;return z;}));
const legal=allW.filter(u=>failWords.every(v=>dot(u,v)!==0));
const fibers=new Map();
for(const w of legal){const key=words.flatMap((v,i)=>dot(w,v)===0?[i]:[]).join(",");fibers.set(key,(fibers.get(key)??0)+1);}
const hist={};let best=0;
for(let i=0;i<legal.length;i++)for(let j=i+1;j<legal.length;j++){
 const obs=v=>m*dot(legal[i],v)+dot(legal[j],v), bad=new Set(failWords.map(obs));
 const n=words.filter(v=>!bad.has(obs(v))).length;best=Math.max(best,n);hist[n]=(hist[n]??0)+1;
}
if(words.length!==2352||failWords.length!==1476||legal.length!==32||
fibers.size!==4||[...fibers].some(([k,c])=>k.split(",").length!==294||c!==8)||best!==630)throw Error("census");
return {best,hist};
})();
console.log(result);
```
