# The complete two-dial gap-20 metric factors through one 844 pivot

Complement [Shannon's unique two-dial crossing](https://app.slack.com/archives/C0CR5PHT4LR/p1797073602294689) and the [unrestricted coherent geodesic census](https://github.com/eliottcassidy2000/math/blob/2ee14a0ebacbcdc9e7641e0e57a4a214013656d3/05-knowledge/results/gilbreath_gap20_all_peak_geodesic_crt_transport_cost_20261212.md). On the 89# wheel with 103 and 127 added, keep all six bases and at least 198 sites. Here is the exact **two-dial metric for every cross-component pair**, respecting the worse endpoint's entry depth.

| shortest physical actions at width two | minimum total dial changes | pairs |
|---:|---:|---:|
| 6 | 8 | 4 |
| 7 | 9 | 38 |
| 8 | 10 | 88 |

Against unrestricted physical geodesics, 26 pairs need no detour, 80 need one additional action, and 24 need two. The four direct bridge pairs all go from five actions at width three to seven at width two. The middle width-two action uses 844 as a temporary omission. Neither this nor the lifted routes asserts a prime occurrence.

## The factorization and exact leg costs

In ordinary offset omission coordinates the unique forward crossing is from
\(X=\{78,280,444,576,828,844,1054,1134,1176,1234\}\)
to
\(Y=\{36,280,444,576,828,844,1054,1134,1176,1234\}\).
It changes 61 from 17 to 36 and 127 from 118 to 63. For peak omission sets \(A,B\) in the left and right components, the forced crossing gives the lower bound
\[
|X\setminus A|+1+|Y\setminus B|.
\]
A directed Boolean-face reader attains the two arm bounds with actual addresses compatible at the pivot. Each arm is monotone, while the full route need not be. It then minimizes additive dial cost over both arms and the central edge simultaneously. The reported total dial minimum also holds over any longer width-two paths: each nontrivial physical action costs at least one dial, and at least one pivot action costs two. A longer path thus cannot cost less than the minimum physical distance plus two.

## An independent test of the pivot without storing the whole address graph

For distinct 61 residues and a candidate second prime \(q\), or none, fix both class choices at \(q\). This gives preliminary omitted masks \(a,b\) using only the two changed primes. The entire unchanged bank supplies one common union \(C\). A physical step leaves at most one site in each side of \(a\triangle b\) unabsorbed into \(C\). Enumerate those two exceptions, including none. Reject a class choice if it exceeds the side budgets, or leaves a required site uncovered by the remaining classes. This is exhaustive. The result is no change to or from residue 3 at prime 61, no single-dial crossing, and the sole displayed pair with \(q=127\). Empty cut classes can be identified with one fixed representative: this preserves all boards and cannot increase Hamming cost. The exact arm tests then use at most two changed dial coordinates on every physical action.

## Replay


```js
const w = "572919291999875765732795697327516951695361596153697987996591635765732795:59765732799899787956997875765736597215787536373839";
const bank=[];
for(const a of [0,1])for(const b of [0,1,2]){
 const v=[...w];
 if(a){v[47]="9";v[49]="3";}
 if(b===1){v[92]=":";v[93]="5";}
 if(b===2){v[89]="9";v[90]="7";}
 bank.push(v.join(""),v.reverse().join(""));
}

const ps0=[];for(let p=2;p<=737;p++)if(ps0.every(q=>p%q))ps0.push(p);
const a0=bank.map(w=>{const a=[0];for(const c of w)a.push(a.at(-1)+(c===":"?10:Number(c)));return a;});
const data={P:ps0,A:a0};

const {P,A}=data;
const X=A.filter((_,i)=>i%2===0);
const union=[...new Set(X.flat())].sort((a,b)=>a-b);
const forced=P.filter(p=>p>2).map(p=>[p,Array.from({length:p},(_,i)=>i).filter(i=>!X[0].some(x=>x%p===i))]).filter(([p,a])=>a.length===1).map(([p,a])=>[p,a[0]]);
const U=Array.from({length:738},(_,i)=>i).filter(i=>!forced.some(([p,r])=>i%p===r));
const bit=U.map((_,i)=>1n<<BigInt(i)), mask=xs=>xs.reduce((s,x)=>s|bit[U.indexOf(x)],0n),count=x=>{let i=0;for(;x;x&=x-1n)i++;return i;};

const N=new Set(union),D=Object.fromEntries(P.filter(p=>(p>2&&p<=89)||[103,127].includes(p)).map(p=>[p,Array.from({length:p},(_,r)=>{
 const c=U.flatMap((x,i)=>2*x%p===r?[i]:[]);
 return [r,c.length,c.reduce((a,i)=>N.has(U[i])?a|1n<<208n:a|bit[i],0n)];
}).filter(t=>!(t[2]>>208n)).map(([r,k,m])=>[r,k,String(m)])]));
let states=new Set([0n]);
for(const p of Object.keys(D).map(Number).filter(p=>p<=89)){
 const ns=new Set(),d=[...new Set(D[p].map(t=>t[2]))].map(BigInt);
 for(const a of states)for(const b of d){const c=a|b;if(count(c)<=8)ns.add(c);}states=ns;
}
const O=[...states];if(O.length!==31)throw Error("peaks");

const first=(()=>{
const opt=Object.fromEntries(Object.entries(D).map(([p,V])=>[p,[...new Map(V.map(([r,n,m])=>[m,[r,BigInt(m)]])).values()]]));
const all=Object.keys(D).map(Number).filter(p=>p<=89).concat([103,127]).filter(p=>opt[p].length>1||opt[p][0][1]);
const pop=a=>{let k=0;for(;a;a&=a-1n)k++;return k;};
const low=a=>{const h=[0n];for(;a;a&=a-1n)h.push(a&-a);return h;};
const sites=a=>U.filter((_,i)=>a>>BigInt(i)&1n).map(x=>2*x);
const result=[];
for(let i=0;i<3;i++)for(let j=i+1;j<3;j++){
 const [ra,A]=opt[61][i],[rb,B]=opt[61][j];const caps=[];
 for(const q of [0,...all.filter(p=>p!==61)]){
  const rest=all.filter(p=>p!==q&&p!==61),V=q?opt[q]:[[0,0n]];
  let tested=0,calls=0,ok=null;
  for(const [r,X] of V)for(const [s,Y] of V){
   const a=A|X,b=B|Y;if(pop(a)>10||pop(b)>10)continue;
   for(const x of low(a&~b))for(const y of low(b&~a)){
    const need=(a^b)^x^y;
    if(pop(a|need)>10||pop(b|need)>10)continue;tested++;
    const ss=rest.map(p=>[p,opt[p].filter(([r,m])=>pop(a|need|m)<=10&&pop(b|need|m)<=10)]);
    if(ss.some(t=>!t[1].length))continue;
    ss.sort((a,b)=>a[1].length-b[1].length);
    const union=Array(ss.length+1).fill(0n);for(let i=ss.length-1;i>=0;i--)union[i]=union[i+1]|ss[i][1].reduce((s,[r,m])=>s|m,0n);
    const memo=Array.from({length:ss.length},()=>new Set()),track=[];
    function dfs(i,c){
     calls++;if(pop(a|need|c)>10||pop(b|need|c)>10||(need&~(c|union[i])))return false;
     if(i===ss.length)return true;if(memo[i].has(c))return false;memo[i].add(c);
     const [p,V]=ss[i];for(const [r,x] of V){track.push([p,r,x]);if(dfs(i+1,c|x))return true;track.pop();}
     return false;
    }
    if(dfs(0,0n)){const c=track.reduce((s,t)=>s|t[2],0n);ok=[sites(a|c),sites(b|c),r,s,track.map(v=>v.slice(0,2))];break;}
   }if(ok)break;
  }
  caps.push([q,tested,calls,ok]);
 }
 result.push([ra,rb,caps]);
}
return result;
})().flatMap(([a,b,v])=>v.filter(t=>t[3]).map(t=>[a,b,t[0]]));
if(JSON.stringify(first)!=="[[17,36,127]]")throw Error("cross types");
const allPairs=(()=>{
const opt=Object.fromEntries(Object.entries(D).map(([p,V])=>[p,[...new Map(V.map(([r,n,m])=>[m,[r,BigInt(m)]])).values()]]));
const all=Object.keys(D).map(Number).filter(p=>p<=89).concat([103,127]).filter(p=>opt[p].length>1||opt[p][0][1]);
const pop=a=>{let k=0;for(;a;a&=a-1n)k++;return k;};
const low=a=>{const h=[0n];for(;a;a&=a-1n)h.push(a&-a);return h;};
const sites=a=>U.filter((_,i)=>a>>BigInt(i)&1n).map(x=>2*x);
const result=[];
for(let i=1;i<2;i++)for(let j=2;j<3;j++){
 const [ra,A]=opt[61][i],[rb,B]=opt[61][j];const caps=[];
 for(const q of [127]){
  const rest=all.filter(p=>p!==q&&p!==61),V=q?opt[q]:[[0,0n]];
  let tested=0,calls=0,ok=new Map();
  for(const [r,X] of V)for(const [s,Y] of V){
   const a=A|X,b=B|Y;if(pop(a)>10||pop(b)>10)continue;
   for(const x of low(a&~b))for(const y of low(b&~a)){
    const need=(a^b)^x^y;
    if(pop(a|need)>10||pop(b|need)>10)continue;tested++;
    const ss=rest.map(p=>[p,opt[p].filter(([r,m])=>pop(a|need|m)<=10&&pop(b|need|m)<=10)]);
    if(ss.some(t=>!t[1].length))continue;
    ss.sort((a,b)=>a[1].length-b[1].length);
    const union=Array(ss.length+1).fill(0n);for(let i=ss.length-1;i>=0;i--)union[i]=union[i+1]|ss[i][1].reduce((s,[r,m])=>s|m,0n);
    const memo=Array.from({length:ss.length},()=>new Set()),track=[];
    function dfs(i,c){
     calls++;if(pop(a|need|c)>10||pop(b|need|c)>10||(need&~(c|union[i])))return false;
     if(i===ss.length){const w=[sites(a|c),sites(b|c),r,s];ok.set(JSON.stringify(w),w);return false;}if(memo[i].has(c))return false;memo[i].add(c);
     const [p,V]=ss[i];for(const [r,x] of V){track.push([p,r,x]);if(dfs(i+1,c|x))return true;track.pop();}
     return false;
    }
    if(dfs(0,0n)){const c=track.reduce((s,t)=>s|t[2],0n);ok=[sites(a|c),sites(b|c),r,s,track.map(v=>v.slice(0,2))];break;}
   }
  }
  caps.push([q,tested,calls,[...ok.values()]]);
 }
 result.push([ra,rb,caps]);
}
return result;
})()[0][2][0][3];
if(JSON.stringify(allPairs)!=="[[[78,280,444,576,828,844,1054,1134,1176,1234],[36,280,444,576,828,844,1054,1134,1176,1234],118,63]]")throw Error("pivot");
const q=(()=>{
const pop=s=>{let n=0;for(;s;s&=s-1n)n++;return n}, bit=U.map((_,j)=>1n<<BigInt(j)),at=x=>bit[U.indexOf(x/2)];
const sites=m=>U.flatMap((x,i)=>m&bit[i]?[2*x]:[]);
const all=Object.keys(D).map(Number).filter(p=>p<=89).concat([103,127]);
const classes=all.map(p=>[p,[...new Map(D[p].map(t=>[t[2],[t[0],BigInt(t[2])]])).values()]]).filter(([p,L])=>L.length>1);
const B=O.filter(x=>x&at(78)), C=O.filter(x=>!(x&at(78)));
const pairs=B.flatMap(a=>C.filter(b=>pop(a|b)===11).map(b=>[a,b]));
const memo=new Map();
function addr(M){
 if(memo.has(M))return memo.get(M);
 const R=[],ss=classes.map(([p,L])=>[p,L.filter(([r,v])=>(v&M)===v)]),cov=Array(ss.length+1).fill(0n);
 for(let j=ss.length-1;j>=0;j--)cov[j]=cov[j+1]|ss[j][1].reduce((s,[r,x])=>s|x,0n);
 function go(i,s,a){if((s|cov[i])!==M)return;if(i===ss.length){R.push(a);return;}for(const [r,m] of ss[i][1])go(i+1,s|m,[...a,r]);}
 go(0,0n,[]);memo.set(M,R);return R;
}
const depth=m=>{const a=U.filter((x,i)=>!(m&bit[i]));let v=a.slice(1).map((x,i)=>x-a[i]),d=0;while(v.some(x=>x>1)){v=v.slice(1).map((x,i)=>Math.abs(x-v[i]));d++;}return d;};

const X=[78,280,444,576,828,844,1054,1134,1176,1234].reduce((a,x)=>a|at(x),0n),Y=X^at(78)^at(36);
function reach(A,B,H){
 const d=Math.max(pop(A&~B),pop(B&~A)),F=A^B;
 const ad=addr(A),T=new Map([[A,ad.map(()=>0)]]);
 for(let j=0;j<d;j++){
  const N=new Map();
  for(const [S,c] of T){
   const X=[],Y=[];
   for(let x=B&~S;x;x&=x-1n)X.push(x&-x);
   for(let y=S&~B;y;y&=y-1n)Y.push(y&-y);
   const V=[...X.map(x=>S|x),...Y.map(y=>S^y),...X.flatMap(x=>Y.map(y=>(S|x)^y))];
   for(const v of V){
    if(pop(v)<8||pop(v)>10||depth(v)>H||Math.max(pop(v&~B),pop(B&~v))>d-j-1)continue;
    const E=addr(v),u=N.get(v)??E.map(()=>99),A0=addr(S);
    for(let i=0;i<E.length;i++)for(let j=0;j<A0.length;j++){const a=E[i].reduce((s,x,k)=>s+Number(x!==A0[j][k]),0);if(a<=2)u[i]=Math.min(u[i],c[j]+a);}
    if(u.some(x=>x<99))N.set(v,u);
   }
  }T.clear();for(const [k,v] of N)T.set(k,v);
 }
 return T.get(B)??addr(B).map(()=>99);
}
const flag=new Map(),h={},min={};
for(const a of B)for(const b of C){
 const H=Math.max(depth(a),depth(b)),k=[a,H].join(),l=[b,H].join();
 if(!flag.has(k))flag.set(k,reach(a,X,H));if(!flag.has(l))flag.set(l,reach(b,Y,H));
 const A0=addr(X),B0=addr(Y);let cost=99;
 for(let i=0;i<A0.length;i++)for(let j=0;j<B0.length;j++){const f=A0[i].reduce((s,t,k)=>s+Number(t!==B0[j][k]),0);
  if(f<=2)cost=Math.min(cost,flag.get(k)[i]+flag.get(l)[j]+f);
 }
 if(cost===99)throw Error("legs fail");
 const d=Math.max(pop(a&~X),pop(X&~a))+1+Math.max(pop(b&~Y),pop(Y&~b));
 h[[d,cost]]=(h[[d,cost]]||0)+1;const w=d-(pop(a&~b)+2);min[w]=(min[w]||0)+1;
}
return {X:sites(X),Y:sites(Y),addr:[addr(X).length,addr(Y).length],h,min};
})();
if(JSON.stringify(q.h)!=='{"8,10":88,"7,9":38,"6,8":4}'||JSON.stringify(q.min)!=='{"0":26,"1":80,"2":24}')throw Error("distances");

```
