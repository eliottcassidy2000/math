# Binary and ternary guard coverage: exact small banks and saturation limits

Keep the [2,352 six-deficit projected tuples](https://github.com/eliottcassidy2000/math/blob/c197a86c1359d4b969b9a78891e0a8265e3f81f8/research/fermat-gilbreath-248-mod6-certifier-classification.md) in the combined 248-gap envelope. There are 876 universally safe tuples. A read uses a weighted interval on the six marked coordinates, killing all nuisance coefficients modulo its reply alphabet. We require acceptance of the actual reference and count all universally safe tuples the decoder can certify with no false acceptance. This differs from [minimizing the noisy query cost for just the reference](https://github.com/eliottcassidy2000/math/blob/3e0535f1598adb19454061ed33ed206e20488219/research/gilbreath-248-ternary-modular-guard-all-fault-budgets.md).

**Two adaptive small-alphabet probes.** Start with modulus 2 or 3; the second modulus and weights can depend on the first answer. Starting binary gives at most **294** certifiable tuples; starting ternary gives **392**. The latter is attained even nonadaptively: use +41's deficit B and the sum A of deficits at +16 and +98, both mod 3. Accept A=0 with B either 0 or 1. So the joint decoder certifies 196 extra tuples beyond the both-zero check, and mixing binary and ternary replies does not improve the two-read optimum. No two binary reads can certify even the actual row.

**Three binary probes.** There are 1,395 three-dimensional row spaces of forms on the six binary deficits. Exactly four have reference fibers disjoint from the bad tuples. The best can certify **294** tuples; taking the parities of +16,+41,+98 attains it. This claim is for fixed three-probe banks. Each of the two small-bank statements permits an arbitrary safe decoder, not just conjunction of reference replies.

**Unlimited probes.** The ceilings are **630** with binary only, **792** with ternary only, and **864** with both. Two tuples agreeing on all componentwise residues cannot be distinguished even adaptively. Conversely reading all six coordinates realizes the residue partition, so these are sharp. The mixed ceiling matches the [independent mod-six argument](https://github.com/eliottcassidy2000/math/blob/1873f69c5caa051e655df9441b4889a87593c428/research/nemenyi_gilbreath_mod6_guard_combined_coverage_crt_frontier.md) by CRT. In particular smaller alphabets can certify the reference quickly but cannot classify all safe cases.

## Replay

The diagram and projected failure census are from Fermat's linked source. Aggregate the tuples by residue modulo 2, 3, or 6, carrying the multiplicity and one bad flag. For each first form and its answer, choose the optimal second form and alphabet separately. A cell of the joint reply table is safe exactly if it has no bad flag. At the zero first answer, rule out second forms whose zero cell is bad, to keep acceptance of the reference. The binary search quotients the three generators by their span. All counts are synthetic projected tuples, not prime frequencies or unconditional height bounds.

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

const dim=6, W=words.map((w,i)=>[w,Number(failWords.some(v=>v.join()===w.join()))]);
const C=W.filter(x=>!x[1]).length;
const vec=(v,q)=>Array.from({length:dim},()=>{let x=v%q;v=(v-x)/q;return x});
const mod=(x,q)=>((x%q)+q)%q;
const stats={};
const Dig=Array.from({length:6},(_,q)=>q<2?[]:Array.from({length:q**6},(_,i)=>vec(i,q)));
const reads=Array.from({length:4},(_,q)=>q<2?[]:Dig[q].filter(a=>a.find(Boolean)===1).map(a=>[a,Uint8Array.from(W.map(([w])=>a.reduce((z,t,j)=>z+t*w[j],0)%q))]));


function pairData(m){
 const data=new Map;for(const [w,b] of W){let v=w.map(x=>x%m),k=v.join(),z=data.get(k);if(!z){z={v,n:0,b:0};data.set(k,z);}z.n++;z.b|=b;}
 return [...data.values()];
}
const DS={2:pairData(2),3:pairData(3),6:pairData(6)};
function cache(m,q){return reads[q].map(([w])=>Uint8Array.from(DS[m].map(({v})=>w.reduce((z,x,i)=>z+x*v[i],0)%q)));}
const cacheSet={2:{2:cache(2,2)},3:{3:cache(3,3)},6:{2:cache(6,2),3:cache(6,3)}};
let results=[];
for(let a of [2,3]){
 let best=-1, witness, first=[];
 for(let w=0;w<reads[a].length;w++){
  const M=Array(a).fill(-1),S=Array(a);
  for(let b of [2,3]){
   const m=a===b?a:6,D=DS[m],U=cacheSet[m];
   const p=U[a][w],Q=U[b], A=new Int32Array(a*b);
   for(let z=0;z<Q.length;z++){
    const q=Q[z];let Bad=0;A.fill(0);
    for(let i=0;i<D.length;i++){const j=b*p[i]+q[i];A[j]+=D[i].n;Bad|=D[i].b<<j;}
    for(let j=0;j<a;j++){
     if(j===0&&Bad&1)continue;
     let n=0;for(let k=0;k<b;k++)if(!(Bad>>(j*b+k)&1))n+=A[j*b+k];
     if(n>M[j]){M[j]=n;S[j]=[b,reads[b][z][0]];}
    }
   }
  }
  const val=M.reduce((x,y)=>x+y,0);
  if(M[0]>=0&&val>best){best=val;witness={first:reads[a][w][0],second:S,branchCounts:M};}
 }
 results.push({a,best,witness});
}
const binary=new Map, by2=reads[2], masks=by2.map(([a])=>a.reduceRight((x,y)=>2*x+y,0)), ind=new Map(masks.map((m,i)=>[m,i]));
for(let i=0;i<63;i++)for(let j=i+1;j<63;j++)for(let k=j+1;k<63;k++){
 const a=masks[i],b=masks[j],c=masks[k];if((a^b)===c)continue;
 const key=[a,b,c,a^b,a^c,b^c,a^b^c].sort((x,y)=>x-y).join();if(!binary.has(key))binary.set(key,[i,j,k]);
}
let bestB=0,wB=null,countB=0;for(const ids of binary.values()){
 let mask=0;const [p,q,r]=ids.map(i=>by2[i][1]);for(let t=0;t<W.length;t++)if(W[t][1])mask|=1<<(4*p[t]+2*q[t]+r[t]);
 if(mask&1)continue;countB++;let n=0;for(let t=0;t<W.length;t++)n+=+!(mask>>(4*p[t]+2*q[t]+r[t])&1);
 if(n>bestB){bestB=n;wB=ids.map(i=>by2[i][0]);}
}

const totalLimits=Object.entries(DS).map(([m,D])=>[m,D.filter(z=>!z.b).reduce((a,z)=>a+z.n,0)]);
if(C!==876||bestB!==294||countB!==4||results[0].best!==294||results[1].best!==392||totalLimits.map(z=>z[1]).join()!=='630,792,864')throw Error({results,totalLimits,bestB,countB});return {C,results,totalLimits,binary:{spaces:binary.size,pin:countB,bestB,wB}};
})();console.log(result);
```
