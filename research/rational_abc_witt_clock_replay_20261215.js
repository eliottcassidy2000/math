// Exact finite examples proving sharpness of the truncated principal-unit clock.
const mod=(x,m)=>(x%m+m)%m;
function mul([a,b],[c,d],m){return [mod(a*c-b*d,m),mod(a*d+b*c-b*d,m)];}
function pow(x,e,m){let y=[1n,0n];for(;e>0n;e>>=1n,x=mul(x,x,m))if(e&1n)y=mul(y,x,m);return y;}
const eq=(x,y)=>x[0]===y[0]&&x[1]===y[1];
let checked=0;
for(const prime of [2n,3n,5n,7n,11n,13n]) for(let l=0n;l<=12n;l++){
 const m=prime**(l+1n), P=prime**l, u=prime===2n?[1n,2n]:[1n+prime,0n];
 if (!eq(pow(u,P,m),[1n,0n])) throw Error("period");
 if(l>0n&&eq(pow(u,P/prime,m),[1n,0n]))throw Error("not sharp");
 checked++;
}
globalThis.console?.log({checked});
