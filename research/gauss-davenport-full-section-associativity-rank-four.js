// Run with node. Exact finite proof companion to full-section associativity.
const parity=x=>{x^=x>>8;x^=x>>4;x^=x>>2;x^=x>>1;return x&1};
function mult(P,v,d){let R=new Set();for(let e of P)for(let j=0;j<d;j++)if((v>>j&1)&&((e>>(2*j)&3)<3)){let f=e+(1<<(2*j));if(R.has(f))R.delete(f);else R.add(f)}return R}
function top(seq,d){let P=new Set([0]);for(let v of seq)P=mult(P,v,d);return P.has((1<<(2*d))-1)}
function decoder(seq,d){return seq.map((_,i)=>{let P=new Set([0]);for(let j=0;j<seq.length;j++)if(i!==j)P=mult(P,seq[j],d);let f=0;for(let j=0;j<d;j++)if(P.has((1<<(2*d))-1-(1<<(2*j))))f|=1<<j;return f})}
function associative(seq,F,d){const B=(u,v)=>seq.reduce((a,w,i)=>parity(F[i]&u)&&parity(F[i]&v)?a^w:a,0);for(let i=0;i<d;i++)for(let j=0;j<d;j++)for(let k=0;k<d;k++)if(B(B(1<<i,1<<j),1<<k)!==B(1<<i,B(1<<j,1<<k)))return false;return true}
function enumerate(d,cap,callback){let n=(1<<d)-1;function go(i,left,a){if(left<0||left>cap*(n-i))return;if(i===n){if(!left)callback(a);return}for(let x=0;x<=cap;x++)go(i+1,left-x,[...a,x])}go(0,3*d,[])}
const expand=a=>a.flatMap((x,i)=>Array(x).fill(i+1));
const GL=[0,1,2].map(j=>v=>v^(((v>>j^v>>(j+1))&1)*((1<<j)|(1<<(j+1)))));GL.push(v=>v^((v&1)<<1));
const St=[v=>v^(((v>>1^v>>2)&1)*6),v=>v^(((v>>2^v>>3)&1)*12),v=>v^((v>>1&1)<<2),v=>v^(v>>1&1)];
function orbit(a,base,maps,seen){let powers=Array.from({length:15},(_,i)=>base**i),id=a.reduce((s,x,i)=>s+x*powers[i],0);if(seen.has(id))return 0;let Q=[id];seen.add(id);for(let z=0;z<Q.length;z++){let v=Q[z],ds=[];for(let i=0;i<15;i++){ds.push(v%base);v=Math.floor(v/base)}for(let f of maps){let k=0;for(let i=0;i<15;i++)k+=ds[i]*powers[f(i+1)-1];if(!seen.has(k)){seen.add(k);Q.push(k)}}}return Q.length}
function solve(seq,F){let piv=[],span=new Set([0]);for(let i=0;i<12;i++)if(!span.has(seq[i])){piv.push(i);for(let x of [...span])span.add(x^seq[i])}let free=Array.from({length:12},(_,i)=>i).filter(i=>!piv.includes(i)),clauses=[];
for(let h=1;h<4096;h++){let a=0,count=[0,0,0,0],T=[0,0,0,0];for(let i=0;i<12;i++)if(h>>i&1){a^=seq[i];for(let j=0;j<4;j++){count[j]+=seq[i]>>j&1;if(F[i]>>j&1)T[j]^=seq[i]}}if(a)continue;let q=count.reduce((a,x,j)=>a|((x>>1&1)<<j),0),cl=[];
for(let l=1;l<16;l++)if(T.every(x=>!parity(l&x))){let row=0n;for(let z=0;z<8;z++)if(h>>free[z]&1)for(let j=0;j<4;j++)if(l>>j&1)row|=1n<<BigInt(4*z+j);cl.push(row|(BigInt(1^parity(l&q))<<32n))}clauses.push(cl)}
const rhs=1n<<32n,mask=rhs-1n;let nodes=0;
const reduce=(x,b)=>{for(let i=31;i>=0;i--)if((x>>BigInt(i)&1n)&&b[i])x^=b[i];return x};
function add(x,b){x=reduce(x,b);if(!(x&mask))return x===0n;for(let i=31;i>=0;i--)if(x>>BigInt(i)&1n){b[i]=x;return true}}
function rec(b){nodes++;while(true){let best=null,changed=false;for(let cl of clauses){let arr=[],sat=false;for(let x of cl){let y=reduce(x,b);if(y===0n){sat=true;break}if(y!==rhs)arr.push(y)}if(sat)continue;arr=[...new Set(arr)];if(!arr.length)return false;if(arr.length===1){if(!add(arr[0],b))return false;changed=true;break}if(!best||arr.length<best.length)best=arr}if(changed)continue;if(!best)return true;let x=best[0];let bb=b.slice();if(add(x,bb)&&rec(bb))return true;let cc=b.slice();return add(x^rhs,cc)&&rec(cc)}}
return {sat:rec(Array(32).fill(0n)),nodes}}
let small=[0,0],quotients=[];for(let d=1;d<=3;d++)enumerate(d,3,a=>{small[0]++;let seq=expand(a);if(!top(seq,d))return;small[1]++;if(!associative(seq,decoder(seq,d),d))throw Error("small nonassoc");if(d===3)quotients.push(a)});console.log("small total,passing",small);
let A=[0,0,0,0,0],seen=new Set();enumerate(4,2,a=>{A[0]++;let sz=orbit(a,3,GL,seen);if(!sz)return;let seq=expand(a);if(!top(seq,4))return;A[1]++;A[2]+=sz;let F=decoder(seq,4);if(!associative(seq,F,4)){A[3]++;A[4]+=sz;let r=solve(seq,F);if(r.sat)throw Error("unexpected lift");console.log("no triple bad",seq,r)}});console.log("no triple total,orbits,passing,bad orbits,bad total",A);seen.clear();
let B=[0,0,0];for(let a of quotients){function split(i,b){if(i===7){B[0]++;let sz=orbit(b,4,St,seen);if(!sz)return;B[1]++;let seq=expand(b);if(!top(seq,4))throw Error("bad quotient");let F=decoder(seq,4);if(!associative(seq,F,4)){B[2]++;let r=solve(seq,F);if(r.sat)throw Error("unexpected lift");console.log("triple bad",seq,r)}return}for(let k=0;k<=a[i];k++)split(i+1,[...b,k,a[i]-k])}split(0,[3])}console.log("triple total,orbits,bad",B);
if(JSON.stringify(small)!=="[1929,1046]"||JSON.stringify(A)!=="[1161615,34,432600,8,99120]"||JSON.stringify(B)!=="[147616,125,6]")throw Error("census mismatch");
