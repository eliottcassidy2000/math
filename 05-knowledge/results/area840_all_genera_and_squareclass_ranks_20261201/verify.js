const assert=(x)=>{if(!x)throw Error('failed assertion')};
const abs=x=>x<0n?-x:x,gcd=(x,y)=>y?gcd(y,x%y):abs(x);
const f=(a,b=1n)=>{if(b<0n){a=-a;b=-b}let g=gcd(a,b);return [a/g,b/g]};
const add=(a,b)=>f(a[0]*b[1]+b[0]*a[1],a[1]*b[1]);
const neg=a=>[-a[0],a[1]], sub=(a,b)=>add(a,neg(b)), mul=(a,b)=>f(a[0]*b[0],a[1]*b[1]),div=(a,b)=>f(a[0]*b[1],a[1]*b[0]);
const eq=(a,b)=>a[0]===b[0]&&a[1]===b[1], af=a=>[abs(a[0]),a[1]],sq=a=>mul(a,a);
const ec=(P,Q)=>{
 if(!P)return Q;if(!Q)return P;
 let [x,y]=P,[u,v]=Q, same=eq(x,u);
 if(same&&eq(y,neg(v)))return null;
 let m=same?div(sub(mul(f(3n),sq(x)),f(44100n)),mul(f(2n),y)):div(sub(v,y),sub(u,x));
 let z=sub(sub(sq(m),x),u);return [z,sub(mul(m,sub(x,z)),y)];
};
const mp=(n,P)=>n===0?null:ec(P,mp(n-1,P));
const P=[f(-150n),f(1800n)],Q=[f(-90n),f(1800n)];
function roots([x,y]){
 let a=af(div(sub(sq(x),f(44100n)),y)), b=af(div(mul(f(420n),x),y)),c=af(div(add(sq(x),f(44100n)),y));
 return [af(sub(a,b)),c,add(a,b)].map(z=>mul(z,f(2n)));
}
const anchors=[3n,3363n,6723n], old=[f(1n),f(2113n),f(9406n),f(211446577n,17424n)];
const newp=[mp(2,Q),ec(mp(2,P),Q),ec(P,mp(2,Q))];
const rr=newp.map(roots);
const vrr=[[1411199n,1412881n,1414561n,1189n],[1334878n,1400218n,1462642n,7293n],[490034n,733034n,913534n,9405n]];
assert(rr.every((r,i)=>r.every((z,j)=>eq(z,f(vrr[i][j],vrr[i][3])))));
function isqrt(x){
 if(x<2n)return x;let a=1n<<BigInt(Math.ceil(x.toString(2).length/2)),b=(a+x/a)>>1n;
 while(b<a){a=b;b=(a+x/a)>>1n}return a;
}
const iss=x=>x>=0n&&isqrt(x)**2n===x;
const pairs=(a)=>a.flatMap((v,i)=>a.slice(i+1).map(w=>v+w));
const scaled=(a,m)=>a.map(z=>{let t=mul(z,f(m*m));assert(t[1]===1n);return t[0]});
function bic(A,L){
 assert(new Set([...A,...L]).size===A.length+L.length&&[...A,...L].every(x=>x>0n));
 assert(A.every(a=>L.every(l=>iss(a+l))));
 assert([...pairs(A),...pairs(L)].every(w=>!iss(w)));
}
const m=9885369780n,bigL=old.concat(rr.map(r=>sub(sq(r[0]),f(3n))));
bic(anchors.map(a=>m*m*a),scaled(bigL,m));
const r0=roots(ec(mp(5,P),mp(6,Q)));
const scale=10581698487639011867849081072617361085849527247740053393019589804n;
assert(r0[0][0]>0n&&r0[0][0]<2n*r0[0][1]);
const A0=scaled(r0.map(sq),scale);
const L0=scaled(old.map(l=>sub(add(l,f(3n)),sq(r0[0]))),scale);
bic(A0,L0);
assert(A0.every(iss)&&A0.every((a,i)=>L0.every((l,j)=>l+a===scaled([add(old[j],f(anchors[i]))],scale)[0])));
function mod(a,p){return ((a%p)+p)%p}
function red(a,p){for(let x=0n;x<p;x++)if(mod(x*a[1]-a[0],p)===0n)return x;throw Error('no reduction')}
for(const [p,n] of [[11n,12],[13n,20]]){
 let ct=1;
 for(let x=0n;x<p;x++)for(let y=0n;y<p;y++)if(mod(y*y-x*x*x+44100n*x,p)===0n)ct++;
 assert(ct===n);
 assert(!Array.from({length:Number(p)},(_,i)=>BigInt(i*i)%p).includes(2n));
 const same=p===11n?old.slice(0,3):[old[3]];
 assert(same.every(x=>red(x,p)===1n));
}
assert(eq(sub(sq(roots(Q)[0]),f(3n)),f(1n)));
function rotation(pi,rev){
 const n=pi.length, R=[];
 for(let a=0;a<3;a++){
   let row=Array.from({length:n},(_,i)=>i);
   for(let i=0;i<a;i++)row=row.map(z=>pi[z]);
   R.push(row.map(z=>z+3));
 }
 for(let z=0;z<n;z++)R.push(rev.includes(z)?[0,2,1]:[0,1,2]);
 const map=x=>x<3?(x+1)%3:pi[x-3]+3;
 assert(pi.every((x,i)=>pi[pi[x]]===i));
 for(let u=0;u<R.length;u++){
   const X=R[u].map(map), Y=R[map(u)], k=Y.indexOf(X[0]);
   assert(k>=0&&X.every((x,i)=>x===Y[(k+i)%Y.length]));
 }
 const seen=new Set(), faces=[];
 for(let u=0;u<R.length;u++)for(let v of R[u]){
   let i=u,j=v,F=[];
   while(!seen.has(i+':'+j)){
      seen.add(i+':'+j);F.push(i+':'+j);
      [i,j]=[j,R[j][(R[j].indexOf(i)+1)%R[j].length]];
   }
   if(F.length){assert(i===u&&j===v);faces.push(F)}
 }
 const im=edge=>edge.split(':').map(x=>map(+x)).join(':');
 const fixedF=faces.filter(F=>F.every(e=>F.includes(im(e)))).length;
 return [faces.map(F=>F.length).sort().join(','),pi.filter((x,i)=>x===i).length,fixedF];
}
const tests=[[[2,5,4,1,0,3],[0,2,4],'4,4,4,4,4,4,4,4,4',0],[[0,3,2,5,4,1],[0,2,4],'4,4,4,4,4,4,4,4,4',3],[[0,1,4,3,6,5,2],[3,5],'4,4,4,4,4,4,6,6,6',4]];
for(const [p,r,F,k] of tests){const v=rotation(p,r);assert(v[0]===F&&v[1]===k&&v[2]===0)}
console.log('Verified seven columns, rank-zero four-column board, reductions and three rotation systems.');

const C=[1n,169n,239n].map(x=>f(2n*x*x,17n));
const l1=old.map(l=>sub(add(l,f(3n)),C[0]));
bic(scaled(C,2244n),scaled(l1,2244n));
const d=3360n*3765n**2n,B2=[3n,3n+d,3n+2n*d],L2=old.map(l=>sub(mul(add(l,f(3n)),f(3765n**2n)),f(3n)));
bic(B2.map(a=>a*132n**2n),scaled(L2,132n));
assert(B2[1]===3n*126001n**2n&&!iss(B2[0]*B2[2])&&!iss(B2[2]));
console.log('Also verified rank one via (119,120,169) and rank two via the first Pell step, for all four original columns.');
