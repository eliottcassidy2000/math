"use strict";

// Row masks encode one fixed set of tournament labels.
function validate(A){
 const n=A.length;
 if(n<1||n>20)throw RangeError("literal replay supports 1..20 vertices");
 for(let u=0;u<n;u++){
  if(!Number.isInteger(A[u])||A[u]<0||A[u]>=2**n||(A[u]>>u&1))throw Error("bad row");
  for(let v=u+1;v<n;v++)if(((A[u]>>v&1)+(A[v]>>u&1))!==1)throw Error("not a tournament");
 }
 return A;
}
function edit(A,arcs){
 const B=A.slice();
 for(const [u,v] of arcs){B[u]^=1<<v;B[v]^=1<<u;}
 return B;
}
function moveSquare(A,E,F){
 validate(A);
 const keys=new Set();
 for(const [u,v] of [...E,...F]){
  if(!Number.isInteger(u)||!Number.isInteger(v)||u<0||v<0||u>=A.length||v>=A.length||u===v)throw Error("bad contact");
  const k=[Math.min(u,v),Math.max(u,v)].join(",");
  if(keys.has(k))throw Error("moves must use disjoint sets of arcs");
  keys.add(k);
 }
 return [A.slice(),edit(A,E),edit(A,F),edit(A,[...E,...F])];
}
function signature([a,b,c,d]){
 return {h:a,u:b-a,v:c-a,w:d-b-c+a,determinant:a*d-b*c,diagonal:b-c};
}
function ordinal(A,B){
 const n=A.length;
 if(n+B.length>20)throw RangeError("literal composition supports at most 20 vertices");
 return A.map(r=>r|(((1<<B.length)-1)<<n)).concat(B.map(r=>r<<n));
}
function grow(A,v,k){
 let L=[];for(let i=0;i<A.length;i++)for(let j=0;j<(i===v?k:1);j++)L.push(i);
 if (L.length>20)throw RangeError("literal inflation supports at most 20 vertices");
 return L.map((u,p)=>L.reduce((x,w,q)=>x|((u===w?p<q:(A[u]>>w&1))?1<<q:0),0));
}
function H(R){
 const n=R.length,L=1<<n, D=new Float64Array(L*n);
 for(let v=0;v<n;v++)D[(1<<v)*n+v]=1;
 for(let m=1;m<L;m++)for(let v=0;v<n;v++)if(D[m*n+v])
  for(let z=R[v]&~m;z;z&=z-1){let b=z&-z,u=31-Math.clz32(b);D[(m|b)*n+u]+=D[m*n+v];}
 const ans=D.subarray((L-1)*n).reduce((x,y)=>x+y,0);
 if(!Number.isSafeInteger(ans))throw RangeError("count exceeds exact Number range");
 return ans;
}
function rail(k){
 const X=2n**BigInt(k),h=6n*X-1n;
 const right=[12n*X-1n,36n*X-1n,4n*X+1n,12n*X+3n];
 const cube=right.map(r=>[h*r,(h+2n)*r]);
 return {h,right,cube,lo:cube[3][0],hi:cube[0][1]};
}
function check(value,label){if(!value)throw Error(label);}
function replay(){
 const A=[14,12,24,16,3], e=[[0,2]];
 const B=[254,252,120,112,224,192,128,12], f=[[0,2]],g=[[2,7]];
 const base=moveSquare(B,f,g);
 for(let k=1;k<=6;k++){
  const {h,right,cube,lo,hi}=rail(k);
  const L=[A,edit(A,e)].map(T=>grow(T,3,k)),R=base.map(T=>grow(T,6,k));
  check(L.every((X,j)=>BigInt(H(X))===h+2n*BigInt(j)),"left rail");
  check(R.every((X,j)=>BigInt(H(X))===right[j]),"right face");
  check(signature(right).w===-16n*2n**BigInt(k)+2n,"right mixed response");
  check(hi-lo===2n&&(hi+lo)/2n%3n===1n,"absolute anti-diagonal");
  check(cube[2][1]<lo&&cube[1][0]>hi,"route barrier");
  if(k<=3)for(let i=0;i<4;i++)for(let j=0;j<2;j++)
   check(BigInt(H(ordinal(L[j],R[i])))===cube[i][j],"literal 3-cube");
  console.log(JSON.stringify({k,right,lo,hi},(_,v)=>typeof v==="bigint"?String(v):v));
 }
 const small=moveSquare([98,84,9,19,37,78,28],[[1,2]],[[2,4]]).map(H);
 check(signature(small).w===-20,"earlier two-switch example");
 for(let a=0;a<128;a++)for(let b=0;b<128;b++){
  const step=x=>x%2?(3*x+1)/2:x/2;
  let x=a,y=b;
  for(let i=0;i<6;i++){
   const s=2**(i+1);
   if(x%2!==y%2){check((a-b)%s!==0,"different Collatz word");break;}
   check((a-b)%s===0,"common legal Collatz prefix");
   x=step(x);y=step(y);
  }
 }
}
if(typeof module!=="undefined")module.exports={moveSquare,signature,ordinal,grow,H,rail,replay};
if(typeof require!=="undefined"&&require.main===module)replay();
