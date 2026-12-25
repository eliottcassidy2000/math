// Exact count of literal odd-start rise cylinders, non-output-sensitive.
function countBand(low,high,d){
const M=8n**BigInt(d),a=Math.ceil(d/2),b=d-a,Q=8n**BigInt(a),R=8n**BigInt(b),lo=(2n**BigInt(low)+6n)/2n,hi=(2n**BigInt(high)+5n)/2n;
function egcd(a,b){let x=1n,y=0n;while(b){let q=a/b;[a,b]=[b,a%b];[x,y]=[y,x-q*y]}return x}
let inv9=(egcd(9n,M)%M+M)%M,gs=[],inv=inv9;
for(let i=0;i<d;i++){gs.push((M-(8n**BigInt(i)*inv)%M)%M);inv=inv*inv9%M}
function walk(l,r,mod,div,fn){const len=r-l,N=2**len,gg=gs.slice(l,r).map(x=>x/div),mask=mod-1n;let q=0n,prev=0;fn(q);for(let k=1;k<N;k++){let g=k^(k>>1),diff=g^prev,i=31-Math.clz32(diff);q=(q+((g&diff)?gg[i]:-gg[i]))&mask;prev=g;fn(q)}}
const bucketN=Number((R+2n**64n-1n)>>64n),sizes=new Uint32Array(bucketN);walk(a,d,R,Q,q=>sizes[Number(q>>64n)]++);let buckets=Array.from(sizes,x=>new BigUint64Array(x)),p=new Uint32Array(bucketN);walk(a,d,R,Q,q=>{let h=Number(q>>64n);buckets[h][p[h]++]=BigInt.asUintN(64,q)});let cum=[0];for(let ar of buckets){ar.sort();cum.push(cum.at(-1)+ar.length)}
function less(x){if(x<=0n)return 0;if(x>=R)return cum.at(-1);let h=Number(x>>64n),key=BigInt.asUintN(64,x),ar=buckets[h];let l=0,r=ar.length;while(l<r){let k=(l+r)>>1;if(ar[k]<key)l=k+1;else r=k}return cum[h]+l}
function ceilDiv(n,d){return n>=0n?(n+d-1n)/d:n/d}
function prefix(H){if(H<0n)return 0n;let res=H%M,whole=H/M,c=0;walk(0,a,M,1n,ar=>{for(let sh of [0n,-M]){let u=ar+sh;let l=ceilDiv(-u,Q),r=ceilDiv(res-u+1n,Q);c+=less(r)-less(l)}});return whole*2n**BigInt(d)+BigInt(c)}
const result=prefix(hi)-prefix(lo-1n);return {low,high,d,count:String(result)}
}
let [l,h,d]=process.argv.slice(2).map(Number);console.log(countBand(l,h,d));
