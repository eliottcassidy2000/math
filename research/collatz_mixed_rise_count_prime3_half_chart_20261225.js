function count3(low,high,d) {
const M=8n**BigInt(d),a=Math.ceil(d/2),b=d-a,Q=8n**BigInt(a),R=8n**BigInt(b),lo=(2n**BigInt(low)+6n)/2n,hi=(2n**BigInt(high)+5n)/2n;
function egcd(a,b){let x=1n,y=0n;while(b){let q=a/b;[a,b]=[b,a%b];[x,y]=[y,x-q*y]}return x}
let inv9=(egcd(9n,M)%M+M)%M,gs=[],inv=inv9;
for(let i=0;i<d;i++){gs.push((M-(8n**BigInt(i)*inv)%M)%M);inv=inv*inv9%M}
function walk(l,r,mod,div,fn){const len=r-l,N=2**len,gg=gs.slice(l,r).map(x=>x/div),mask=mod-1n;let q=0n,prev=0;fn(q);for(let k=1;k<N;k++){let g=k^(k>>1),diff=g^prev,i=31-Math.clz32(diff);q=(q+((g&diff)?gg[i]:-gg[i]))&mask;prev=g;fn(q)}}
const bucketN=Number((R+2n**64n-1n)>>64n),sizes=new Uint32Array(3*bucketN);
function index(q){return Number(q%3n)*bucketN+Number(q>>64n)}
walk(a,d,R,Q,q=>sizes[index(q)]++);let buckets=Array.from(sizes,x=>new BigUint64Array(x)),p=new Uint32Array(3*bucketN);
walk(a,d,R,Q,q=>{let h=index(q);buckets[h][p[h]++]=BigInt.asUintN(64,q)});
let cum=[];for(let r=0;r<3;r++){let c=[0];for(let i=0;i<bucketN;i++){let ar=buckets[r*bucketN+i];ar.sort();c.push(c.at(-1)+ar.length)}cum.push(c)}
function less(x,r){if(x<=0n)return 0;if(x>=R)return cum[r].at(-1);let h=Number(x>>64n),key=BigInt.asUintN(64,x),ar=buckets[r*bucketN+h];let l=0,z=ar.length;while(l<z){let k=(l+z)>>1;if(ar[k]<key)l=k+1;else z=k}return cum[r][h]+l}
function ceilDiv(n,d){return n>=0n?(n+d-1n)/d:n/d}
function partial(L,U){if(U<L)return 0n;let c=0;walk(0,a,M,1n,ar=>{for(let t=-1n;t<=2n;t++){let base=ar+t*M,l=ceilDiv(L-base,Q),r=ceilDiv(U-base+1n,Q);if(r<=0n||l>=R)continue;let forbidden=((1n-base)%3n+3n)%3n*(Q%3n)%3n;for(let z=0;z<3;z++)if(BigInt(z)!==forbidden)c+=less(r,z)-less(l,z)}});return BigInt(c)}
const period=3n*M,L=lo/period,U=hi/period;let count=(L===U)?partial(lo%period,hi%period):partial(lo%period,period-1n)+partial(0n,hi%period)+(U-L-1n)*2n*2n**BigInt(d);
return {low,high,d,count:String(count)}
}
const [l,h,d]=process.argv.slice(2).map(Number);console.log(count3(l,h,d));
