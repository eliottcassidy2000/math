function period9(d){
let M=8n**BigInt(d),a=Math.ceil(d/2),b=d-a,Q=8n**BigInt(a),R=8n**BigInt(b);
function egcd(a,b){let x=1n,y=0n;while(b){let q=a/b;[a,b]=[b,a%b];[x,y]=[y,x-q*y]}return x}
let inv9=(egcd(9n,M)%M+M)%M,gs=[],inv=inv9;for(let i=0;i<d;i++){gs.push((M-8n**BigInt(i)*inv%M)%M);inv=inv*inv9%M}
function walk(l,r,mod,div,fn){let gg=gs.slice(l,r).map(x=>x/div),q=0n,prev=0;fn(q);for(let k=1;k<2**(r-l);k++){let g=k^(k>>1),diff=g^prev,i=31-Math.clz32(diff);q=(q+((g&diff)?gg[i]:-gg[i]))&(mod-1n);prev=g;fn(q)}}
let bank=Array.from({length:9},()=>[]);walk(a,d,R,Q,q=>bank[Number(q%9n)].push(q));for(let arr of bank)arr.sort((x,y)=>x<y?-1:x>y?1:0);
function lower(arr,x){let l=0,r=arr.length;while(l<r){let m=(l+r)>>1;if(arr[m]<x)l=m+1;else r=m}return l}
let c=Array(9).fill(0n);walk(0,a,M,1n,ar=>{let cut=(M-ar+Q-1n)/Q;for(let z=0;z<9;z++){let k=lower(bank[z],cut),r=Number((ar+Q*BigInt(z))%9n),s=Number((BigInt(r)-M%9n+9n)%9n);c[r]+=BigInt(k);c[s]+=BigInt(bank[z].length-k)}});if(c.reduce((a,b)=>a+b,0n)!==2n**BigInt(d))throw Error("sum");
let result=[];let P=2n**BigInt(81-3*d),M9=M%9n;for(let i=0;i<16;i++){let q=BigInt(16+i)*P,arr=Array(9).fill((P/9n)*2n**BigInt(d));for(let j=0n;j<P%9n;j++){let shift=Number((q+j)*M9%9n);for(let r=0;r<9;r++)arr[(r+shift)%9]+=c[r]}arr[Number(q*M9%9n)]--;arr[Number((q+P)*M9%9n)]++;if(arr.reduce((x,y)=>x+y,0n)!==P*2n**BigInt(d))throw Error("period");result.push(arr.map(String))}return {d,c:c.map(String),result}
}
for(let d=16;d<=27;d++)console.log(JSON.stringify(period9(d)));
