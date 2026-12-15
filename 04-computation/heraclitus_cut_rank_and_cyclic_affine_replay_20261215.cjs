// Independent finite regressions for the spectral-cut audit and cyclic accepting flats.
{
"use strict";
const ok=(v,msg)=>{if(!v)throw Error(msg)};
function rank(a){a=a.slice();let n=0;for(let j=0;j<24;j++){let p=a.findIndex((x,i)=>i>=n&&(x>>j&1));if(p<0)continue;[a[n],a[p]]=[a[p],a[n]];for(let i=n+1;i<a.length;i++)if(a[i]>>j&1)a[i]^=a[n];n++}return n}
function* perms(a){if(!a.length){yield [];return}for(let i=0;i<a.length;i++)for(const p of perms(a.filter((_,j)=>i!==j)))yield [a[i],...p]}
const cells=n=>Array.from({length:n},(_,i)=>i);
const rr=(p,S)=>p.filter((v,i)=>(S>>i&1)&&!(S>>v&1)).length;
function cc(p){let seen=new Set(),c=0;for(const i in p){let x=+i;if(seen.has(x))continue;c++;while(!seen.has(x)){seen.add(x);x=p[x]}}return c}
let total=0;
for(let n=1;n<=7;n++)for(const p of perms(cells(n))){
 const a=Array(n).fill(0);p.forEach((j,i)=>a[j]=1<<i);
 let best=n;
 for(let d=0;d<(1<<n);d++)best=Math.min(best,rank(a.map((x,i)=>x^((d>>i&1)<<i))));
 ok(best===n-cc(p),"rank/cycle");
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)
  ok(rr(p,1<<i)+rr(p,1<<j)-rr(p,(1<<i)|(1<<j))===+(p[i]===j)+ +(p[j]===i),"two-atom inversion");
 total++;
}
let profiles=0;
for(let m=2;m<=8;m++)for(let c=1;c<=m;c++){
 const p=cells(2*m).map(i=>i<m?i+m:i-m);
 const len=m-c+1;
 for(let j=0;j<len;j++)p[m+j]=(j+1)%len;
 ok(cc(p)===c,"cycle profile");
 for(let j=1;j<2*m;j++)ok(rr(p,(1<<j)-1)===Math.min(j,2*m-j),"ray profile");
 profiles++;
}
let binary=0;
for(let x=0;x<512;x++){
 const a=[x&7,(x>>3)&7,(x>>6)&7];
 let best=3;
 for(let d=0;d<32;d++)best=Math.min(best,rank([a[0]^(d&3),a[1]^((d>>2)&3),a[2]^((d>>4)<<2)]));
 ok(best===Math.max(+(!!(a[2]&3)),+(!!((a[0]|a[1])&4))),"single cut");
 binary++;
}
console.log(JSON.stringify({total,profiles,binary}));

}
{
"use strict";
const ok=(b,m)=>{if(!b)throw Error(m)};
const pop=(x)=>{let n=0;for(;x;x&=x-1)n++;return n};
function* subsets(n,k,start=0,a=[]){if(!k){yield a;return}for(let i=start;i<=n-k;i++)yield* subsets(n,k-1,i+1,a.concat(i))}
function* rrefs(n,k){
 for(const piv of subsets(n,k)){
  let cols=[];for(let i=0;i<k;i++)for(let j=piv[i]+1;j<n;j++)if(!piv.includes(j))cols.push([i,j]);
  for(let t=0;t<(1<<cols.length);t++){
   const rows=piv.map(j=>1<<j);
   cols.forEach(([i,j],l)=>{if(t>>l&1)rows[i]|=1<<j});
   yield rows;
  }
 }
}
function ws(n,w){return Array.from({length:n},(_,a)=>{let b=0;for(let j=0;j<w;j++)b|=1<<((a+j)%n);return b})}
let charts=0,accepted=0;
for(let n=1;n<=8;n++)for(let w=1;w<n;w++){
 const k=Math.ceil(n/w),s=k*w-n,W=ws(n,w);
 let min=n,opts=0;
 for(const rows of rrefs(n,k)){
  const code=[0];for(const r of rows)for(const z of code.slice())code.push(z^r);
  const lists=W.map(U=>code.map((x,b)=>x&&(x&U)===x?b:0).filter(Boolean));
  if(lists.some(x=>!x.length))continue;
  for(let b=0;b<(1<<k);b++){
   charts++;
   if(!lists.every(l=>l.some(i=>pop(i&b)%2)))continue;
   accepted++;opts++;
   const fixed=code.filter(x=>pop(x)===1).length;
   min=Math.min(min,fixed);
   if(!s)ok(fixed===k,"rigidity");
  }
 }
 ok(min===Math.max(0,k-s),"fixed coordinate floor");
 if(!s)ok(opts===w,"periodic charts");
}
let builds=0;
for(let n=1;n<=240;n++)for(let w=1;w<n;w++){
 const k=Math.ceil(n/w),s=k*w-n,t=Math.min(k,s);
 const d=Array.from({length:k},(_,i)=>+(i<t)),e=d.map(x=>w-x);
 for(let left=s-t;left>0;){let j=e.findIndex(z=>z>2);ok(j>=0,"allocate");e[j]--;left--}
 let total=0;const S=[];
 for(let i=0;i<k;i++){
  total+=e[i];ok(e[(i+1)%k]>d[i],"separate supports");
  S.push([total%n,d[i]]);
 }
 ok(total===n,"circumference");
 for(let a=0;a<n;a++)ok(S.some(([x,diam])=>(x-a+n)%n+diam<w),"coverage");
 builds++;
}
console.log(JSON.stringify({charts,accepted,builds}));

}
