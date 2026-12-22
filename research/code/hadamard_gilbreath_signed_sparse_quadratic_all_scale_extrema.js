
function pop(n){let c=0;while(n){n&=n-1;c++}return c}
const T=Array.from({length:15+1},(_,mask)=>Array.from({length:4},(_,b)=>{let out=0;for(let j=0;j<4;j++)if(mask>>j&1)for(let z=0;z<2;z++){let x=j>>1,y=j&1,p=x+y+z,q=p===0||p===3?0:p===2?1:2;if(b===3||q===b)out|=1<<((y<<1)|z)}return out}));
const P=[0,2,3,4,6,7,8,9,10,11,12];
function seam(h,S){let state=15;for(let i=0;i<13;i++){let j=P.indexOf(i),b=j<0?3:(h>>j&1)?(S>>j&1?2:1):0;state=T[state][b];if(!state)return 0}return 1}
function top(P){let v=0;for(let M=6;M>=0;M--){let q=0;for(let j=0;j<8;j++)if((j&M)===M)q^=P>>j&1;v|=q<<(6-M)}return v}
function sig4(a){return ((a>>3&1))|((a>>2&1)<<1)|((a>>1&1)<<2)|((a&1)<<3)}
function data(t){let n=1<<t,L=[];let tab=new Map;for(let a=0;a<n;a++)for(let b=0;b<n;b++)for(let c=0;c<n;c++){let P=0,Q=0;for(let i=0;i<t;i++){let r=(a>>i&1)|((b>>i&1)<<1)|((c>>i&1)<<2);P^=1<<r;Q|=1<<r}
let J=1;for(let j=0;j<8;j++)if(Q>>j&1){let V=J;for(let x=0;x<16;x++)if(V>>x&1)J|=1<<(x^(1|(j<<1)));}
let r=pop(J),f=n/r,g=0,h=0;for(let j=0;j<16;j++)if(J>>j&1){if((j&7)!==2)g++;if((j&7)!==2&&(j&7)!==5)h++}let z={P:top(P),J,f,L0:g*f,L1:h*f};let key=Object.values(z).join(',');if(!tab.has(key))tab.set(key,{...z,m:0});tab.get(key).m++}return [...tab.values()]}
let D=Array.from({length:4},(_,i)=>data(i));
console.log('groups',D.map(x=>x.length));
const masks=new Set();for(let d of D)for(let {P,J}of d)for(let x=0;x<16;x++)if(J>>x&1)masks.add(sig4(x)|(P<<4));console.log('seam masks',masks.size);

function poly(S,which,t){let accept={};for(let mask of masks)accept[mask]=seam(mask,S);let a=D.map(d=>{let P={};for(let {P:p,J,f,L0,L1,m}of d){let u=0;for(let x=0;x<16;x++)if(J>>x&1)u+=accept[sig4(x)|(p<<4)];let l=which?L1:L0;P[l]=(P[l]??0n)+BigInt(f*u*m)}return P});
let out={...a[t]};if(t===2)out[2]=(out[2]??0n)-16n;if(t===3)for(let[l,c]of Object.entries(a[1])){out[2*l]=(out[2*l]??0n)-48n*c;out[l]=(out[l]??0n)+2n*c}return out}
function sub(a,b){let p={...a};for(let[k,v]of Object.entries(b))p[k]=(p[k]??0n)-v;return p}
function evalp(P,m){return Object.entries(P).reduce((x,[b,c])=>x+c*BigInt(b)**BigInt(m),0n)}
function dominance(P){let Q=Object.entries(P).filter(([k,v])=>v).map(([k,v])=>[Number(k),v]).sort((a,b)=>b[0]-a[0]);if(!Q.length)return {ok:true,M:0};let [b,c]=Q[0];if(c<0n)return{ok:false,M:Infinity};let bad=Q.filter(x=>x[1]<0n);if(!bad.length)return{ok:true,M:0};let d=bad[0][0],a=bad.reduce((u,[_,v])=>u-v,0n);let m=0;while(c*BigInt(b)**BigInt(m)<a*BigInt(d)**BigInt(m))m++;for(let i=0;i<m;i++)if(evalp(P,i)<0n)return{ok:false,M:m};return{ok:true,M:m}}
for(let t=1;t<=3;t++)for(let w=0;w<=1;w++){let pp=Array.from({length:2048},(_,S)=>poly(S,w,t));let M=0,bad=[];let candidates=[];for(let m of [0,1,2,3,4,5,6,8,12,20,40]){let Z=pp.map(p=>evalp(p,m)),z=Z.reduce((a,b)=>w?(a<b?a:b):(a>b?a:b));let i=Z.findIndex(v=>v===z);if(!candidates.includes(i))candidates.push(i)}
console.log('cand',t,w,candidates.map(S=>({S,P:Object.fromEntries(Object.entries(pp[S]).filter(([k,v])=>v).map(([k,v])=>[k,String(v)]))})));
if(candidates.length===1){let p=pp[candidates[0]];for(let i=0;i<pp.length;i++){let z=dominance(w?sub(pp[i],p):sub(p,pp[i]));if(!z.ok)bad.push(i);else M=Math.max(M,z.M)}if(bad.length)throw Error('dominance failed');console.log('allm',t,w,'bad',bad.length,'M',M)}
else{let p=pp[candidates.at(-1)];let threshold=0;for(let i=0;i<pp.length;i++){let Q=w?sub(pp[i],p):sub(p,pp[i]);let z=dominance(Q);if(z.M===Infinity){bad.push(i);continue}threshold=Math.max(threshold,z.M)}if(bad.length)throw Error('eventual dominance failed');console.log('eventualM',threshold,'badInfinity',bad.length);let seen=[];for(let m=0;m<threshold;m++){let Z=pp.map(p=>evalp(p,m)),z=Z.reduce((a,b)=>w?(a<b?a:b):(a>b?a:b));seen.push([m,Z.findIndex(v=>v===z),String(z)])}console.log('early',seen)}
}
