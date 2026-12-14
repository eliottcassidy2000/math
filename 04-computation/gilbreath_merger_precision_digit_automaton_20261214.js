function eligible(s,h){
 const mod=2**h,t=h-1,n=2**t;
 const calc=(m)=>{const out=[1];for(let j=0;j<m;j++){out.push(0);for(let i=out.length-1;i>0;i--)out[i]=(out[i]-out[i-1]+mod)%mod;}return out;};
 const conv=(a,b)=>{const p=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)p[i+j]=(p[i+j]+a[i]*b[j])%mod;return p;};
 const trim=a=>{while(a.length>1&&a.at(-1)===0)a.pop();return a;};const Q=Array.from({length:h},(_,i)=>2**i);
 if(s<t){let total=0n;for(let m=1;m<2**s;m++){const a=conv(calc(m),Q);for(let r=1;r<m;r++)if(a[r])total++;}return{total,states:0};}
 const P=calc(n), N=1n<<BigInt(s), memo=new Map();
 const add=(map,p,k)=>{const str=trim(p).join(",");const a=map.get(str);if(a)a[1]+=k;else map.set(str,[p,k]);};
 let states=new Map(), top=0;
 for(let m0=0;m0<n;m0++)add(states,conv(calc(m0),Q),1n);
 for(let j=0;j<s;j++){const next=new Map();for(const [key,[a,k]] of states){
   if(!memo.has(key)){const c=conv(a,P);memo.set(key,[[a.filter((_,i)=>i%2===0),a.filter((_,i)=>i%2===1)],[c.filter((_,i)=>i%2===0),c.filter((_,i)=>i%2===1)]].map(v=>v.map(w=>w.length?w:[0])));}
   const tr=memo.get(key);for(let e=0;e<=(j<s-t?1:0);e++)for(const b of tr[e])add(next,b.slice(),k);
 }states=next;top=Math.max(top,states.size);}
 let raw=0n;for(const [a,k] of states.values())if(a[0])raw+=k;
 for(let d=0n;d<BigInt(h)&&d<N;d++)raw-=N-d;
 return{total:raw-(N-1n),states:top};
}

const assert=require("node:assert/strict");
function direct(s,h){let row=[0n],answer=0n;const M=1n<<BigInt(h);
 for(let n=2;n<2**s-1;n++){const next=Array(n).fill(0n);next[0]=1n;next[n-1]=-1n;
  for(let j=0;j<row.length;j++){next[j]+=row[j];next[j+1]-=row[j];}row=next;
  answer+=BigInt(row.filter(x=>x%M!==0n).length);
 }return answer;
}
for(let s=1;s<=10;s++)for(let h=1;h<=5;h++)assert.equal(eligible(s,h).total,direct(s,h));
// For h=2 the homogeneous transition occurs s-1 times, then one fixed readout step.
const trim=a=>{while(a.length>1&&a.at(-1)===0)a.pop();return a;};
const pow2=[1,2,1];
function mul(a,b){let p=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)p[i+j]=(p[i+j]+a[i]*b[j])%4;return p}
const init=[[1,2],mul([1,3],[1,2])], states=[];
const seen=new Set();function add(a){if(!a.length)a=[0];trim(a);const k=a.join(",");if(!seen.has(k)){seen.add(k);states.push(a);}}
for(const a of init)add(a);
for(let i=0;i<states.length;i++)for(const a of [states[i],mul(states[i],pow2)])for(const eps of [0,1])add(a.filter((_,j)=>j%2===eps));
for(let s=1;s<=states.length+3;s++){const e=BigInt(s),raw=eligible(s,2).total+3n*(1n<<e)-2n;
 assert.equal(18n*raw,(2n*e+19n)*3n**e+9n);}
console.log("homogeneous h=2 states",states.length);
for(const s of [3,4,5,6,16,32,64]) console.log(s,Array.from({length:5},(_,i)=>eligible(s,i+1).total.toString()));
