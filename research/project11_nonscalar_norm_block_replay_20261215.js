function mul(a,b){const c=Array(a.length+b.length-1).fill(0n);for(let j=0;j<a.length;j++)for(let k=0;k<b.length;k++)c[j+k]+=a[j]*b[k];return c;}
function power(a,m){let r=[1n];while(m--)r=mul(r,a);return r;}
const val=(x,p)=>{if(!x)return Infinity;let v=0;while(x%p===0n){x/=p;v++;}return v;};
const dist=(a,b,p)=>Math.min(...a.map((u,j)=>val(u-b[j],p)));
let checked=0,split=0;
for(const p of [2n,3n,5n,7n])for(let L=1;L<=4;L++)for(let m=1;m<=12;m++)for(let j=-2n;j<3n;j++)for(let s=0;s<=3;s++){
 const a=Array.from({length:L+1},(_,i)=>i===L?1n:j+BigInt(i)),b=a.slice();b[L-1]+=p**BigInt(s);
 if(dist(power(a,m),power(b,m),p)!==(s===0?0:s+val(BigInt(m),p)))throw Error("power");
 const c=[-1n,1n],d=[-1n-p**BigInt(s||1),1n];
 const f=[0n,1n],g=[p**BigInt(s||1),1n];
 if(dist(mul(power(f,m),power(c,3)),mul(power(g,m),power(d,3)),p)!==(s||1)+Math.min(val(BigInt(m),p),val(3n,p)))throw Error("split");
 checked++;split++;
}
console.log({checked,split});
