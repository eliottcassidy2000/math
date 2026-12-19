# An eleven-hole conflict on A,A,A,A,C; no rank above 23

**Finite exact.** Continue the [four-through-nine witnesses](https://github.com/eliottcassidy2000/math/blob/49c2a5e96810c7d7d945da4790346e09dbb110c5/research/erdos-gilbreath-mixed-five-real-tape-conflicts-four-through-nine.md) and [Shannon's ten-hole witness](https://github.com/eliottcassidy2000/math/blob/c6add880432c6baf2b80c8e7fc68eff11fe2caf1/research/shannon-gilbreath-ten-hole-conflict-on-five-fixed-tapes.md). At prime **101**, shifts (0,36,10,8,35) leave exactly eleven mark-free residues: 17,33,49,51,61,69,71,89,92,94,99. The eleven named holes fill them one apiece. A CRT lift pins only the target and primes through 61, then explicitly checks all omitted primes. Its start spread is **104499096049943005971642208**. Every proper subset passes every prime.

For the same tape multiset at *any* spread the maximum size is at most **24**. This bound and the witness concern residue admissibility, not prime occurrence.

## Upper certificate

A single A tape has seven individually admissible holes; the only remaining local conflict is the pair (142,288), giving a maximum of six. The C tape has six individually admissible holes and all six can stay. This is checked by enumerating at most 128 subsets for each tape. In any larger minimal conflict the selected holes on each individual tape must be locally admissible; otherwise a failing subset on one tape would already be a proper conflict, or the entire conflict would be a local conflict of size at most two. Thus the rank is at most 30.

At a blocking prime every selected hole must have its own residue outside *all* marked classes. Otherwise deleting it would leave that wheel filled. To exclude 29 and 30, we check there is no packing of 29 such private residues with at most six locally admissible holes per block, even without demanding that the wheel fill. For sizes 24 through 28, we additionally check exact wheel coverage. The target prime is always at most 235 plus the conflict size, hence at most 265. For each local allocation of holes, fix an A of maximal allocation at shift zero, order the other A copies by allocation, and in ties order by shift. The state search rejects incompatibilities between hole and mark residues, pairs with shared hole residues, empty continuation lists, and insufficient remaining coverage. All placements are still represented because the A tapes are identical before translation.

## Replay

```js
const X=[[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,82,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,8,18,24,30,38,44,50,60,68,72,78,84,92,102,108,110,114,122,128,134,138,140,144,152,162,170,180,182,192,194,198,204,212,222,224,234,242,248,254,260,270,278,282,284,290,294],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,214,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,210,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,4,10,12,16,24,34,40,46,52,60,70,72,82,90,96,100,102,112,114,124,132,142,150,154,156,160,166,172,180,184,186,192,202,210,216,222,226,234,244,250,256,264,270,276,286,294]];
function local(X){
 const P=Array.from({length:264},(_,i)=>i+2).filter(p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;});
 const ok=z=>P.every(p=>p>z.length||new Set(z.map(x=>x%p)).size<p);
 return X.map(A=>{
  const H=Array.from({length:A.at(-1)-1},(_,i)=>i+1).filter(x=>!A.includes(x)&&ok(A.concat(x)));
  const best=[],min=[];
  for(let m=0;m<1<<H.length;m++){
   const J=H.filter((_,j)=>m>>j&1), q=ok(A.concat(J));
   if(q&&J.length===6)best.push(J);
   if(q&&J.length>6)throw Error("individual rank");
   if(!q&&J.every((_,i)=>ok(A.concat(J.filter((_,j)=>j!==i)))))min.push(J);
  }
  if(!best.length||min.some(j=>j.length>2))throw Error("local conflict");
  return {H,best,min};
 });
}
function lift(X,p0,marks,hh,C){
 const w=[0,0,0,0,2], base=w.map(i=>X[i]), augmented=base.map((l,b)=>l.concat(hh.filter(([i])=>i===b).map(([,x])=>x)));
 const P=Array.from({length:244},(_,i)=>i+2).filter(p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;}).filter(p=>p<=235+hh.length);
 let R=[0n,0n,0n,0n,0n], M=1n;
 for(const p of P.filter(p=>p<=C||p===p0)){
  let v=marks;
  if(p!==p0){
   const a=augmented.map(z=>{const s=new Set(z.map(x=>x%p));return Array.from({length:p},(_,j)=>j).find(j=>!s.has(j));});
   if(a.includes(undefined))throw Error("unsafe own tape");
   v=a.map(x=>(a[0]+p-x)%p);
  }
  const q=BigInt(p), m=Number(M%q), inv=Array.from({length:p-1},(_,i)=>i+1).find(k=>k*m%p===1);
  R=R.map((z,i)=>z+M*BigInt((v[i]+p-Number(z%q))*inv%p));M*=q;
 }
 const t=R.map((a,i)=>a+BigInt(2*i)*M), A=base.flatMap((z,i)=>z.map(x=>t[i]+BigInt(x)));
 const H=hh.map(([i,x])=>{if(base[i].includes(x)||x<=0||x>=base[i].at(-1))throw Error("not a hole");return t[i]+BigInt(x);});
 const block=Z=>P.filter(p=>new Set(Z.map(x=>Number(x%BigInt(p)))).size===p);
 if(block(A.concat(H)).join()!==String(p0)||H.some((_,i)=>block(A.concat(H.filter((_,j)=>i!==j))).length))return null;
 return {t:t.map(String),M:String(M),left:H.map(x=>Number(x%BigInt(p0))).sort((a,b)=>a-b)};
}
const z=lift(X,101,[0,36,10,8,35],[[1,82,17],[4,200,33],[0,150,49],[2,142,51],[0,162,61],[3,162,69],[2,162,71],[0,190,89],[2,82,92],[1,58,94],[2,190,99]],61);
if(!z||z.t.at(-1)!=="104499096049943005971642208"||z.left.join()!=="17,33,49,51,61,69,71,89,92,94,99")throw Error("eleven");
function privateBound(X,r,rank){
const P=Array.from({length:264},(_,i)=>i+2).filter(p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;});
const B=[0,2].map(t=>Array.from({length:7},(_,n)=>{const H=r[t].H;if(!n)return [[]];return Array.from({length:1<<H.length},(_,i)=>H.filter((_,k)=>i>>k&1)).filter(y=>y.length===n&&r[t].min.every(z=>!z.every(a=>y.includes(a))));}));
const patterns=[];for(let a=6;a>=0;a--)for(let b=a;b>=0;b--)for(let c=b;c>=0;c--)for(let d=c;d>=0;d--){const e=rank-a-b-c-d;if(e>=0&&e<=6)patterns.push([a,b,c,d,e]);}
const pop=x=>x.toString(2).replace(/0/g,"").length;
for(const p of P){const D=new Map();function mk(t,n){let key=[t,n].join();if(D.has(key))return D.get(key);
 let Z=[];for(let s=0;s<p;s++){const a=X[t===1?2:0].reduce((v,x)=>v|1n<<BigInt((x+s)%p),0n);if(pop(a)+rank>p)continue;
 for(const H of B[t][n]){const b=H.reduce((v,x)=>v|1n<<BigInt((x+s)%p),0n);if(!(a&b)&&pop(b)===n)Z.push({s,a,b,m:a|b,H});}}
 D.set(key,Z);return Z;
}
const ok=(a,b)=>!(a.b&b.m)&&!(b.b&a.m);
for(const v of patterns){const A=mk(0,v[0]).filter(q=>q.s===0), W=v.map((n,j)=>mk(j===4?1:0,n));let S=[];
 function dfs(i,C){
  if(i===5)return true;
  for(const q of C[i]){const prev=S.at(-1);if(i<4&&i>0&&v[i]===v[i-1]&&q.s<prev.s)continue;
   const next=C.slice();let go=true;for(let j=i+1;j<5;j++){next[j]=C[j].filter(o=>ok(o,q));if(!next[j].length){go=false;break;}}
   if(go){S.push(q);if(dfs(i+1,next))return true;S.pop();}
  }
  return false;
 }
 W[0]=A;
 if(dfs(0,W))return {rank,p,pattern:v,boxes:S.map(({s,H})=>[s,H])};
}}
return {rank,none:true};
}
function fullBound(X,r,rank){
const P=Array.from({length:264},(_,i)=>i+2).filter(p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;});
const B=[0,2].map(t=>Array.from({length:7},(_,n)=>{const H=r[t].H;if(!n)return [[]];return Array.from({length:1<<H.length},(_,i)=>H.filter((_,k)=>i>>k&1)).filter(y=>y.length===n&&r[t].min.every(z=>!z.every(a=>y.includes(a))));}));
const patterns=[];for(let a=6;a>=0;a--)for(let b=a;b>=0;b--)for(let c=b;c>=0;c--)for(let d=c;d>=0;d--){const e=rank-a-b-c-d;if(e>=0&&e<=6)patterns.push([a,b,c,d,e]);}
const pop=x=>x.toString(2).replace(/0/g,"").length;
for(const p of P.filter(p=>p<=235+rank)){const F=(1n<<BigInt(p))-1n;const D=new Map();function mk(t,n){let key=[t,n].join();if(D.has(key))return D.get(key);
 let Z=[];for(let s=0;s<p;s++){const a=X[t===1?2:0].reduce((v,x)=>v|1n<<BigInt((x+s)%p),0n);if(pop(a)+rank>p)continue;
 for(const H of B[t][n]){const b=H.reduce((v,x)=>v|1n<<BigInt((x+s)%p),0n);if(!(a&b)&&pop(b)===n)Z.push({s,a,b,m:a|b,H});}}
 D.set(key,Z);return Z;
}
const ok=(a,b)=>!(a.b&b.m)&&!(b.b&a.m);
for(const v of patterns){const A=mk(0,v[0]).filter(q=>q.s===0), W=v.map((n,j)=>mk(j===4?1:0,n));let S=[];
 function dfs(i,C,fu){
  if(i===5)return fu===F;
  let F1=fu,ub=0;for(let j=i;j<5;j++){let add=0n,m=0;for(const q of C[j]){add|=q.m;m=Math.max(m,pop(q.m&~fu));}F1|=add;ub+=m;}if(F1!==F||ub<pop(F^fu))return false;
  for(const q of C[i]){const prev=S.at(-1);if(i<4&&i>0&&v[i]===v[i-1]&&q.s<prev.s)continue;
   const next=C.slice();let go=true;for(let j=i+1;j<5;j++){next[j]=C[j].filter(o=>ok(o,q));if(!next[j].length){go=false;break;}}
   if(go){S.push(q);if(dfs(i+1,next,fu|q.m))return true;S.pop();}
  }
  return false;
 }
 W[0]=A;
 if(dfs(0,W,0n))return {rank,p,pattern:v,boxes:S.map(({s,H})=>[s,H])};
}}
return {rank,none:true};
}
const R=local(X);
if(!privateBound(X,R,29).none||[28,27,26,25,24].some(n=>!fullBound(X,R,n).none))throw Error("upper certificate");
```
