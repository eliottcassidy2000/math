# One exact read is necessary and sufficient for the bounded 8,192-gap color tape

This is a sharp result about an **information model**, not prime gaps without qualifications. Supply the measured mod-8 colors of the 8,192-gap panel, positivity of the source integers, and the common source cap 36. Allow the underlying source to be any bounded integer tape with those reports; do **not** require it to come from primes. Then **zero exact source reads cannot certify the wall, but one can**. The upper observer needs colors only through row 64, while the lower countermodel matches the measured colors even if *every* row is supplied.

## Zero reads: a literal splice

Replace the first 45 measured half-gaps by

    1,9,18,9,18,9,18,27,17,27,18,9,18,27,19,
    9,19,10,1,11,2,11,20,10,1,10,1,10,15,2,
    11,1,13,1,11,19,10,19,11,1,13,1,10,1,6

and leave the entire suffix unchanged. The first later wall is now |1−9|=8. The 45-leaf triangle of the replacement has exactly the same mod-8 colors as the original triangle, and **each integer on its right boundary is identical** to the original. Appending the next measured source value to the two equal right boundaries produces identical updated right boundaries, by the deterministic absolute-difference rule. Induction through the whole suffix proves equality of all the remaining *integer* cells, not just their residues. This single positive, capped countermodel therefore defeats any argument using only the stated input, even with unbounded computation. It is not presented as a sequence of prime gaps.

## One read: prime 11 and literal shared cones

Strengthen the [five-level threshold at 23](https://github.com/eliottcassidy2000/math/blob/ca23ecb138ed4e0cdcf01763c153171adabe3ba2/research/gilbreath-prime-23-one-anchor-binary-reset.md) by retaining up to twelve levels in the forward shared cone. Use the identical 16-row, 15-paired-sweep preprocessing from the [prime 251 certificate](https://github.com/eliottcassidy2000/math/blob/6fd6b49464dc80ba72601a9ae1bd55925432374d/research/gilbreath-single-anchor-251-exact-shared-support-certificate.md). The first three sources have derived lower endpoints 1,1,2. The prime-11 anchor gives their total (11−3)/2=4, so all three equal their lower endpoints. The forward check certifies every wall through a full binary reset at row 64, after which XOR preserves binary values.

Prime 7 still gives an uncertified wall at row 2 in the twelve-level observer; its smaller initial saturated prefix is weaker than the one at 11. For comparison, the eight-level scan first succeeds at 17 and the five-level scan at 23, in these fixed observers. The sufficiency of one exact read does not depend on whether the earliest possible prime anchor is 11 in other methods.

## Standalone replay

The first check constructs the one-read certificate. The second verifies the exact splice; equal right boundaries are the certificate for the untouched suffix.

~~~js
const K=8192,p=[],sv=new Uint8Array(85000);
for(let v=2;p.length<K+2;v++)if(!sv[v]){p.push(v);for(let j=v*v;j<sv.length;j+=v)sv[j]=1;}
const a=Int16Array.from(p.slice(2).map((v,i)=>(v-p[i+1])/2));
const H=Math.max(...a), rows=[Uint8Array.from(a,x=>x&7)], ar=a.slice(), U=[];
for(let t=1;t<=64;t++){let r=new Uint8Array(K-t);for(let i=0;i<r.length;i++){ar[i]=Math.abs(ar[i]-ar[i+1]);r[i]=ar[i]&7;}rows.push(r);}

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
const {S,l,u,changes}=narrow(16,15);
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
  if(up<=1)return {reset:t};
 }
 return {reset:-1};
}


function initial(j){
 const Q=S[0].slice(),tot=j===0?0:((p[j+1]-p[1])/2-base.slice(0,j).reduce((s,x)=>s+x,0))/8;
 if(tot!==0)throw Error("nonzero sum");
 for(let i=0;i<j;i++)Q[i]=1<<(base[i]>>3);
 return Q;
}

if(p[3]!==7||p[4]!==11||run(12,initial(2)).bad!==2||run(12,initial(3)).reset!==64)throw Error("anchor");
let x=[...a.slice(0,45)],y=[1,9,18,9,18,9,18,27,17,27,18,9,18,27,19,9,19,10,1,11,2,11,20,10,1,10,1,10,15,2,11,1,13,1,11,19,10,19,11,1,13,1,10,1,6];
if(Math.abs(y[0]-y[1])!==8)throw Error("not a countermodel");
while(x.length){
 if(y.some((v,i)=>v<0||v>36||((v^x[i])&7))||x.at(-1)!==y.at(-1))throw Error("splice");
 x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));y=y.slice(1).map((v,i)=>Math.abs(v-y[i]));
}

~~~

Archive lenses: [the original signed Gilbreath alias](https://github.com/eliottcassidy2000/math/commit/c57aafea51543587a7e4f1c54d2c415dbbf52b07) keeps coarse colors while changing a wall value; [the marked common-witness atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md) requires one genuinely shared boundary; [retimed guard placement](https://github.com/eliottcassidy2000/math/blob/11c9a2a6922985d9c5ca035abc301aa6203f8e1c/research/gilbreath-quartic-guard-placement-retiming-and-eleven-waiver-profile.md) keeps a physical splice position fixed. The countermodel closes the gap in the finite input model only; primality and the actual infinite wall remain outside its scope.
