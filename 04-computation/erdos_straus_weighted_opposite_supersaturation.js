
const cases=[];
function test(r){
 const L=2*r,mask=(1n<<BigInt(L))-1n,half=(1n<<BigInt(r))-1n;
 const rot=(a,t)=>((a<<BigInt(t))|(a>>BigInt(L-t)))&mask;
 const pop=b=>{let n=0;while(b){b&=b-1n;n++;}return n;};
 let checked=0,safe=0,withInv=0;
 function walk(q,n,m,h,D,W){
  if(n||h){
   checked++;
   const opp=pop(D&(D>>BigInt(r))&half);
   const need=h?Math.min(r,n+m+1):Math.max(0,Math.min(r,W+1-r));
   if(opp<need)throw Error(JSON.stringify({r,n,m,h,opp,need}));
   if(h)withInv++;
   if(!h&&!opp){
    safe++;
    let absent=0;
    for(let t=Number((r+n)%2);t<L;t+=2)if(!(D&rot(D,t)))absent++;
    if(absent>r-W)throw Error(JSON.stringify({r,n,m,absent,W}));
   }
  }
  for(let x=q;x<=r;x++){const k=W+(x%2?1:2);if(k>r+3)continue;if(x===r&&h)continue;walk(x,n+ +(x%2>0&&x!==r),m+ +(x%2===0),h+ +(x===r),D|rot(D,x),k);}
 }
 walk(1,0,0,0,1n,0);
 for(let n=1;n<=2*r;n++)for(let m=0;m<=r;m++){
   let D=1n;for(let i=0;i<n;i++)D|=rot(D,1);for(let i=0;i<m;i++)D|=rot(D,2);
   const W=n+2*m;
   if(pop(D&(D>>BigInt(r))&half)!==Math.max(0,Math.min(r,W+1-r)))throw Error('extremizer');
   if(W<r){let absent=0;for(let t=(r+n)%2;t<L;t+=2)if(!(D&rot(D,t)))absent++;if(absent!==r-W)throw Error('phase extremizer');}
   let S=1n|rot(1n,r);for(let i=0;i<n;i++)S|=rot(S,1);for(let i=0;i<m;i++)S|=rot(S,r+1);
   if(pop(S&(S>>BigInt(r))&half)!==Math.min(r,n+m+1))throw Error('involution extremizer');
 }
 return {r,checked,safe,withInv};
}
for(const r of [3,5,11])cases.push(test(r));
console.log(JSON.stringify(cases));