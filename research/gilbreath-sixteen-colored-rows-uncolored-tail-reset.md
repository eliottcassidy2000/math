# Fifteen colored difference rows suffice for the finite Gilbreath certificate

The measured 8,192-gap panel can be certified with supplied mod-8 colors only at the **source and the first 15 difference rows**, under the same source cap 36. No exact gap or prime anchor beyond the starting 3 is needed: [the single non-skipping barrier at 11](https://github.com/eliottcassidy2000/math/blob/de7dcf2710f5696cdcd6d26c95f77e06d8151892/research/euler-gilbreath-width-three-single-nonskip-barrier.md) pins the seed (1,1,2). After row 15 no measured color, wall or interior, enters the certificate. The purely propagated supports become binary at row **81**, later than the former 64-row reset but with substantially less supplied data.

This does still use measured colors on the wall and off it through row 15. It is not a claim of optimal color count, or a statement about the infinite prime sequence.

## Transfer the domains, not the unobserved colors

Use the [bidirectional shared-diamond preprocessing](https://github.com/eliottcassidy2000/math/blob/6fd6b49464dc80ba72601a9ae1bd55925432374d/research/gilbreath-single-anchor-251-exact-shared-support-certificate.md), now on only the first fifteen difference rows, with positivity at the source. Pin the first three source masks using the known non-skipping barrier. Compute the directed twelve-level forward supports through row 15, retaining holes and intersecting with the preprocessed masks. At this point convert each mask to its list of allowed **integer values** and discard the color channel entirely.

For all later cells, use literal shared cones of depth sixteen. As a new rightmost leaf is appended, its new right boundary is computed by the absolute-difference recurrence. Reject the branch at its first value outside a stored support. No step asks whether the result has the same measured residue as the true value. Actual realizations survive induction because each projected support contains them and a shared integer is never split into two choices. If a cell has a singleton one-row support, the more expensive cone check can be skipped without weakening that cell. The left wall is checked on the whole retained support, and the maximum over **every** cell is at most one in row 81. Binary absolute differences then agree with XOR for the remaining rows.

A shorter transfer gives a useful tradeoff: keeping colors through row 27 and then using only two-level joins already certifies the wall and resets at row 172. The deeper uncolored join removes another eleven supplied rows.

## Standalone replay

The fixture computes colors only for rows 0 through 15. The tail function has no access to any later measured value, even for testing.

~~~js
const K=8192,p=[],sv=new Uint8Array(85000);
for(let v=2;p.length<K+2;v++)if(!sv[v]){p.push(v);for(let j=v*v;j<sv.length;j+=v)sv[j]=1;}
const a=Int16Array.from(p.slice(2).map((v,i)=>(v-p[i+1])/2));
const H=Math.max(...a), rows=[Uint8Array.from(a,x=>x&7)], ar=a.slice(), U=[];
for(let t=1;t<=15;t++){let r=new Uint8Array(K-t);for(let i=0;i<r.length;i++){ar[i]=Math.abs(ar[i]-ar[i+1]);r[i]=ar[i]&7;}rows.push(r);}

function narrow(depth,passes){
 const S=rows.slice(0,depth+1).map((row,t)=>Uint8Array.from(row,c=>{
  let m=(1<<(Math.floor((36-c)/8)+1))-1;
  return t===0&&c===0?m&~1:m;
 }));
 const pos=[0,1,2], upper=x=>31-Math.clz32(x),lower=x=>31-Math.clz32(x&-x);
 function sweep(t){
  let ch=0,R=rows[t-2],T=rows[t-1],V=rows[t], A=S[t-2],B=S[t-1],C=S[t];
  for(let i=0;i<V.length;i++){
    let a=A[i],b=A[i+1],d=A[i+2],e=B[i],f=B[i+1],g=C[i], pa=0,pb=0,pd=0,pe=0,pf=0,pg=0;
    for(let aa=a;aa;aa&=aa-1){const ia=lower(aa),x=R[i]+8*ia;
     for(let bb=b;bb;bb&=bb-1){const ib=lower(bb),y=R[i+1]+8*ib,z=Math.abs(x-y);
      if((z&7)!==T[i]||!(e>>(z>>3)&1))continue;
      for(let dd=d;dd;dd&=dd-1){const id=lower(dd),w=R[i+2]+8*id,h=Math.abs(y-w),v=Math.abs(z-h);
       if((h&7)!==T[i+1]||!(f>>(h>>3)&1)||(v&7)!==V[i]||!(g>>(v>>3)&1))continue;
       pa|=1<<ia;pb|=1<<ib;pd|=1<<id;pe|=1<<(z>>3);pf|=1<<(h>>3);pg|=1<<(v>>3);
      }
     }
    }
    if(!pg)throw Error('empty exact cone');
    if(pa!==a||pb!==b||pd!==d||pe!==e||pf!==f||pg!==g){
      ch++; A[i]=pa;A[i+1]=pb;A[i+2]=pd;B[i]=pe;B[i+1]=pf;C[i]=pg;
    }
  }
  return ch;
 }
 let changes=[];
 for(let p=0;p<passes;p++){let n=0;
  for(let t=2;t<=depth;t++)n+=sweep(t);
  for(let t=depth;t>=2;t--)n+=sweep(t);
  changes.push(n);if(!n)break;
 }
 return {S,l:S.map((row,t)=>Uint8Array.from(row,(m,i)=>rows[t][i]+8*lower(m))),u:S.map((row,t)=>Uint8Array.from(row,(m,i)=>rows[t][i]+8*upper(m))),changes};
}
const {S,l,u,changes}=narrow(15,15);
if(a.some((x,i)=>l[0][i]>x||u[0][i]<x))throw Error('invalid direct source');
const base=Uint8Array.from(l[0]),q=Uint8Array.from(a,(x,i)=>(x-base[i])/8), cap=Uint8Array.from(base,(x,i)=>(u[0][i]-x)/8);
function caps(A,B){
 let r=Uint8Array.from(a,(x,i)=>B.has(i)?x:base[i]+8*cap[i]);
 let l=0;
 for(let j of A){
  let E=0;for(let i=l;i<j;i++)if(!B.has(i))E+=q[i];
  for(let i=l;i<j;i++)if(!B.has(i))r[i]=base[i]+8*Math.min(cap[i],E);
  l=j;
 }
 return r;
}
const vals=Array.from({length:8},(_,c)=>Array.from({length:32},(_,m)=>[0,1,2,3,4].filter(i=>(m>>i)&1).map(i=>8*i+c)));
function run(depth,initial){
 const Q=[initial];const sz=depth+1,edge=new Uint8Array(sz*sz);
 function gate(t,i){
  const c=rows[t][i],prev=Q[t-1],r=rows[t-1],a=vals[r[i]][prev[i]],b=vals[r[i+1]][prev[i+1]];
  let out=0;
  for(const x of a)for(const y of b){const z=Math.abs(x-y);if((z&7)===c)out|=1<<(z>>3);}
  const d=Math.min(depth,t);
  if(d<=1||!(out&(out-1)))return out;
  const s=t-d;let m=0;
  function go(j){
   const at=i+j;
   for(const x of vals[rows[s][at]][Q[s][at]]){
    let v=x,valid=true;edge[j*sz]=v;
    for(let k=1;k<=j;k++){
     v=Math.abs(v-edge[(j-1)*sz+k-1]);const l=at-k;
     if(k<d&&((v&7)!==rows[s+k][l]||!(Q[s+k][l]&(1<<(v>>3))))){valid=false;break;}
     edge[j*sz+k]=v;
    }
    if(!valid)continue;
    if(j===d){if((v&7)===c){m|=1<<(v>>3);if(m===out)return true;}}
    else if(go(j+1))return true;
   }
   return false;
  }
  go(0);return m;
 }
 for(let t=1;t<rows.length;t++){
  let up=0;const v=new Uint8Array(K-t);
  for(let i=0;i<v.length;i++){
   const q=gate(t,i)&(S[t]?.[i]??31);if(!q)throw Error("empty");
   if(i===0&&(q!==1||rows[t][0]>1))return {bad:t};
   v[i]=q;up=Math.max(up,rows[t][i]+8*(31-Math.clz32(q)));
  }
  Q.push(v);
  if(up<=1)return {reset:t,Q};
 }
 return {Q};
}



function tail(full,D,d){
 const hist=full.Q.slice(0,D+1).map((q,t)=>Array.from(q,(m,i)=>vals[rows[t][i]][m]));
 const W=d+1,edge=new Uint8Array(W*W),marks=new Int32Array(37),tmp=new Uint8Array(37),ms=new Uint8Array(37);
 let epoch=0;
 for(let t=D+1;t<Math.min(K,350);t++){
  const P=hist[t-1], Q=Array(K-t),start=t-d,base=hist[start];let mx=0;
  for(let i=0;i<K-t;i++){
   ++epoch;let n=0;
   for(const a of P[i])for(const b of P[i+1]){
    const v=Math.abs(a-b);if(marks[v]!==epoch){marks[v]=epoch;tmp[n++]=v;}
   }
   if(d>1&&n>1){
    let left=n;
    function feed(j){
     const at=i+j;
     choices:for(const x of base[at]){
      let v=x;edge[j*W]=x;
      for(let h=1;h<=j;h++){
       v=Math.abs(v-edge[(j-1)*W+h-1]);if(h<d&&!hist[start+h][at-h].includes(v))continue choices;
       edge[j*W+h]=v;
      }
      if(j===d){if(marks[v]===epoch){marks[v]=-epoch;if(!--left)return true;}}
      else if(feed(j+1))return true;
     }
     return false;
    }
    feed(0);let z=0;for(let j=0;j<n;j++)if(marks[tmp[j]]===-epoch)tmp[z++]=tmp[j];n=z;
   }
   let m=0;Q[i]=Array.from(tmp.slice(0,n));for(const v of Q[i])m=Math.max(m,v);
   if(!n)throw Error("empty");
   if(i===0&&m>1)return {bad:t,m};
   mx=Math.max(mx,m);
  }
  hist[t]=Q;
  if(mx<=1)return {reset:t};
 }
 return {unknown:true};
}
const I=S[0].slice();I[0]=I[1]=I[2]=1;

const R=run(12,I);
if(!R.Q||R.Q.length!==16)throw Error("colored prefix");
const out=tail(R,15,16);
if(out.reset!==81)throw Error(JSON.stringify(out));

~~~

Archive connections: [the finite early anchor](https://github.com/eliottcassidy2000/math/blob/2fa26cf3dc5bba8e3433977f67f8cbd0ae784339/research/euler-gilbreath-prime-11-twelve-level-anchor.md) separates the source seed from the measured color tape; [the deeper wall-free observer](https://github.com/eliottcassidy2000/math/blob/fa69f378c6d54ffe44aaca4eebd34a3ea426ae62/research/gilbreath-wall-free-variable-depth-supports.md) keeps the actual right edge when forgetting the oldest sources; [the exact-support holes census](https://github.com/eliottcassidy2000/math/blob/ab10d51f39be31425a4caa65422a2c5d9d3b83a3/research/euler-gilbreath-positive-closure-residue-holes.md) explains why interval endpoints alone can lose a deduction. Here the switch keeps literal integer support and removes the measurement, rather than using guessed colors.
