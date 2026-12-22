{
function graph(S){let R=S.length-1,side=R+1,V=R,ids=new Int32Array(side*side);ids.fill(-1);let states=[];for(let a=0;a<=R;a++)if(S[a])for(let b=Math.max(0,a-V);b<=Math.min(R,a+V);b++)if(S[b]){ids[a*side+b]=states.length;states.push([a,b])}
let E=states.map(([a,b])=>[2*b-a-1,2*b-a+1].filter(c=>c>=0&&c<=R&&ids[b*side+c]>=0).map(c=>ids[b*side+c]));
let idx=new Int32Array(E.length),lo=new Int32Array(E.length),stack=[],on=new Uint8Array(E.length),seq=0,comps=[];idx.fill(-1);
function rec(i){idx[i]=lo[i]=seq++;stack.push(i);on[i]=1;for(let j of E[i])if(idx[j]<0){rec(j);lo[i]=Math.min(lo[i],lo[j])}else if(on[j])lo[i]=Math.min(lo[i],idx[j]);if(lo[i]===idx[i]){let c=[],j;do{j=stack.pop();on[j]=0;c.push(j)}while(j!==i);if(c.length>=2&&c.some(j=>states[j][0]===states[j][1]))comps.push(c)}}
for(let i=0;i<E.length;i++)if(idx[i]<0)rec(i);
let best={rate:0};for(let C of comps){let I=new Map(C.map((i,j)=>[i,j])),F=C.map(i=>E[i].flatMap(j=>I.has(j)?[I.get(j)]:[]));if(!F.some(e=>e.length===2)){if(best.rate<1)best={rate:1,C,F,states,sites:[...new Set(C.flatMap(i=>states[i]))]};continue}
let w=Array(C.length).fill(1),rate=0;for(let t=0;t<180;t++){let y=F.map((es,i)=>w[i]+es.reduce((a,j)=>a+w[j],0)),mx=Math.max(...y);rate=mx-1;w=y.map(v=>v/mx)}
if(rate>best.rate)best={rate,C,F,states,sites:[...new Set(C.flatMap(i=>states[i]))].sort((a,b)=>a-b)}}
return best}
function primes(n){let out=[];for(let p=3;p<=n;p+=2)if(out.every(q=>q*q>p||p%q))out.push(p);return out}
function admissible(A){for(let p of primes(A.length))if(new Set(A.map(x=>x%p)).size===p)return false;return true}
let seed=12345;function rng(n){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return(seed>>>0)%n}
function make(R){let s=Array(R+1).fill(true);for(let p of primes(R+1)){let count=s.reduce((a,b)=>a+b,0);if(p>count)break;let c=Array(p).fill(0);for(let i=0;i<s.length;i++)if(s[i])c[i%p]++;if(c.some(x=>x===0))continue;let cand=c.map((v,i)=>({i,v})).sort((a,b)=>a.v-b.v);let r=cand[rng(Math.min(p,3))].i;for(let i=r;i<s.length;i+=p)s[i]=false}return s}

function cert(S){let R=Math.max(...S),G=graph(Array.from({length:R+1},(_,i)=>S.includes(i))),F=G.F,v=Array(F.length).fill(1n);for(let i=0;i<1600;i++)v=F.map((E,j)=>v[j]+E.reduce((s,k)=>s+v[k],0n));let scale=1000000000000n,low=10n*scale,hi=0n;for(let i=0;i<F.length;i++){let a=F[i].reduce((s,j)=>s+v[j],0n)*scale,b=v[i],l=a/b,h=(a+b-1n)/b;if(l<low)low=l;if(h>hi)hi=h}
let root=G.C.findIndex(j=>G.states[j][0]===G.states[j][1]),w=Array(F.length).fill(0n);w[root]=1n;let A=[];for(let j=1;j<=96;j++){w=F.map(E=>E.reduce((s,j)=>s+w[j],0n));if(j%4===0)A.push(String(w[root]));}return{S,Gstates:F.length,root:G.states[G.C[root]],low:String(low),hi:String(hi),A,omitted:primes(S.length).map(p=>[p,Array.from({length:p},(_,j)=>j).filter(j=>!S.some(x=>x%p===j))])}}
let S0=[0,1,3,4,6,10,15,19,21,24,28,31,33,34,36,39,43,45,46,48,49],S1=[4,5,7,10,14,17,19,20,25,32,38,43,47,49,50,52,53,55,59,64,68,70,73,77,80,82,83,85,88,92,94,95,97,98];console.log(cert(S0));console.log(cert(S1))
}
{
function graph(S){let R=S.length-1,side=R+1,V=R,ids=new Int32Array(side*side);ids.fill(-1);let states=[];for(let a=0;a<=R;a++)if(S[a])for(let b=Math.max(0,a-V);b<=Math.min(R,a+V);b++)if(S[b]){ids[a*side+b]=states.length;states.push([a,b])}
let E=states.map(([a,b])=>[2*b-a-1,2*b-a+1].filter(c=>c>=0&&c<=R&&ids[b*side+c]>=0).map(c=>ids[b*side+c]));
let idx=new Int32Array(E.length),lo=new Int32Array(E.length),stack=[],on=new Uint8Array(E.length),seq=0,comps=[];idx.fill(-1);
function rec(i){idx[i]=lo[i]=seq++;stack.push(i);on[i]=1;for(let j of E[i])if(idx[j]<0){rec(j);lo[i]=Math.min(lo[i],lo[j])}else if(on[j])lo[i]=Math.min(lo[i],idx[j]);if(lo[i]===idx[i]){let c=[],j;do{j=stack.pop();on[j]=0;c.push(j)}while(j!==i);if(c.length>=2&&c.some(j=>states[j][0]===states[j][1]))comps.push(c)}}
for(let i=0;i<E.length;i++)if(idx[i]<0)rec(i);
let best={rate:0};for(let C of comps){let I=new Map(C.map((i,j)=>[i,j])),F=C.map(i=>E[i].flatMap(j=>I.has(j)?[I.get(j)]:[]));if(!F.some(e=>e.length===2)){if(best.rate<1)best={rate:1,C,F,states,sites:[...new Set(C.flatMap(i=>states[i]))]};continue}
let w=Array(C.length).fill(1),rate=0;for(let t=0;t<180;t++){let y=F.map((es,i)=>w[i]+es.reduce((a,j)=>a+w[j],0)),mx=Math.max(...y);rate=mx-1;w=y.map(v=>v/mx)}
if(rate>best.rate)best={rate,C,F,states,sites:[...new Set(C.flatMap(i=>states[i]))].sort((a,b)=>a-b)}}
return best}
function primes(n){let out=[];for(let p=3;p<=n;p+=2)if(out.every(q=>q*q>p||p%q))out.push(p);return out}
function admissible(A){for(let p of primes(A.length))if(new Set(A.map(x=>x%p)).size===p)return false;return true}
let seed=12345;function rng(n){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return(seed>>>0)%n}
function make(R){let s=Array(R+1).fill(true);for(let p of primes(R+1)){let count=s.reduce((a,b)=>a+b,0);if(p>count)break;let c=Array(p).fill(0);for(let i=0;i<s.length;i++)if(s[i])c[i%p]++;if(c.some(x=>x===0))continue;let cand=c.map((v,i)=>({i,v})).sort((a,b)=>a.v-b.v);let r=cand[rng(Math.min(p,3))].i;for(let i=r;i<s.length;i+=p)s[i]=false}return s}

let S=[4,5,7,10,14,17,19,20,25,32,38,43,47,49,50,52,53,55,59,64,68,70,73,77,80,82,83,85,88,92,94,95,97,98],R=Math.max(...S),G=graph(Array.from({length:R+1},(_,i)=>S.includes(i))),F=G.F,root=G.C.findIndex(j=>G.states[j][0]===49&&G.states[j][1]===49);if(root<0)throw Error('root');let w=Array(F.length).fill(0n);w[root]=1n;let seq=[1n];for(let j=1;j<=4*(2*F.length+1);j++){w=F.map(E=>E.reduce((s,j)=>s+w[j],0n));if(j%4===0)seq.push(w[root]);else if(w[root])throw Error('wrong period')}
let prime=1000000007n;function mod(a){return (a%prime+prime)%prime}function pow(a,k){let x=1n;for(;k;k>>=1n,a=mod(a*a))if(k&1n)x=mod(x*a);return x}
function BM(s){let C=[1n],B=[1n],L=0,m=1,b=1n;for(let n=0;n<s.length;n++){let d=mod(s[n]);for(let i=1;i<=L;i++)d=mod(d+(C[i]??0n)*s[n-i]);if(d===0n){m++;continue}let T=C.slice(),coef=mod(d*pow(b,prime-2n));while(C.length<B.length+m)C.push(0n);for(let i=0;i<B.length;i++)C[i+m]=mod(C[i+m]-coef*B[i]);if(2*L<=n){L=n+1-L;B=T;b=d;m=1}else m++}return C.slice(0,L+1)}
let Q=BM(seq).map(a=>a>prime/2n?a-prime:a);let P=[];for(let n=0;n<seq.length;n++){let c=0n;for(let j=0;j<Q.length&&j<=n;j++)c+=Q[j]*seq[n-j];if(n<Q.length)P.push(c);else if(c)throw Error('exact recurrence fail '+[n,c])}while(P.at(-1)===0n)P.pop();
console.log({root:G.states[G.C[root]],states:F.length,period4:true,seq:seq.slice(0,16).map(String),Q:Q.map(String),P:P.map(String)})
}
{
function graph(S){let R=S.length-1,side=R+1,V=R,ids=new Int32Array(side*side);ids.fill(-1);let states=[];for(let a=0;a<=R;a++)if(S[a])for(let b=Math.max(0,a-V);b<=Math.min(R,a+V);b++)if(S[b]){ids[a*side+b]=states.length;states.push([a,b])}
let E=states.map(([a,b])=>[2*b-a-1,2*b-a+1].filter(c=>c>=0&&c<=R&&ids[b*side+c]>=0).map(c=>ids[b*side+c]));
let idx=new Int32Array(E.length),lo=new Int32Array(E.length),stack=[],on=new Uint8Array(E.length),seq=0,comps=[];idx.fill(-1);
function rec(i){idx[i]=lo[i]=seq++;stack.push(i);on[i]=1;for(let j of E[i])if(idx[j]<0){rec(j);lo[i]=Math.min(lo[i],lo[j])}else if(on[j])lo[i]=Math.min(lo[i],idx[j]);if(lo[i]===idx[i]){let c=[],j;do{j=stack.pop();on[j]=0;c.push(j)}while(j!==i);if(c.length>=2&&c.some(j=>states[j][0]===states[j][1]))comps.push(c)}}
for(let i=0;i<E.length;i++)if(idx[i]<0)rec(i);
let best={rate:0};for(let C of comps){let I=new Map(C.map((i,j)=>[i,j])),F=C.map(i=>E[i].flatMap(j=>I.has(j)?[I.get(j)]:[]));if(!F.some(e=>e.length===2)){if(best.rate<1)best={rate:1,C,F,states,sites:[...new Set(C.flatMap(i=>states[i]))]};continue}
let w=Array(C.length).fill(1),rate=0;for(let t=0;t<180;t++){let y=F.map((es,i)=>w[i]+es.reduce((a,j)=>a+w[j],0)),mx=Math.max(...y);rate=mx-1;w=y.map(v=>v/mx)}
if(rate>best.rate)best={rate,C,F,states,sites:[...new Set(C.flatMap(i=>states[i]))].sort((a,b)=>a-b)}}
return best}
function primes(n){let out=[];for(let p=3;p<=n;p+=2)if(out.every(q=>q*q>p||p%q))out.push(p);return out}
function admissible(A){for(let p of primes(A.length))if(new Set(A.map(x=>x%p)).size===p)return false;return true}
let seed=12345;function rng(n){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return(seed>>>0)%n}
function make(R){let s=Array(R+1).fill(true);for(let p of primes(R+1)){let count=s.reduce((a,b)=>a+b,0);if(p>count)break;let c=Array(p).fill(0);for(let i=0;i<s.length;i++)if(s[i])c[i%p]++;if(c.some(x=>x===0))continue;let cand=c.map((v,i)=>({i,v})).sort((a,b)=>a.v-b.v);let r=cand[rng(Math.min(p,3))].i;for(let i=r;i<s.length;i+=p)s[i]=false}return s}

let S0=[0,1,3,4,6,10,15,19,21,24,28,31,33,34,36,39,43,45,46,48,49],S=[4,5,7,10,14,17,19,20,25,32,38,43,47,49,50,52,53,55,59,64,68,70,73,77,80,82,83,85,88,92,94,95,97,98],old=new Set(S0.map(x=>x+49)),G=graph(Array.from({length:99},(_,i)=>S.includes(i))),F=G.F,root=G.C.findIndex(j=>G.states[j][0]===49&&G.states[j][1]===49),st=G.C.map(j=>G.states[j]),bad=st.map(([a,b])=>!old.has(a)||!old.has(b));let queue=[[root,0]],p=new Map([[root+',0',null]]),goal=null;
for(let i=0;i<queue.length&&!goal;i++){let [v,b]=queue[i];for(let u of F[v]){let c=b||bad[u]?1:0,key=u+','+c;if(p.has(key))continue;p.set(key,[v,b]);queue.push([u,c]);if(u===root&&c){goal=[u,c];break}}}
let path=[];while(goal){path.push(st[goal[0]]);goal=p.get(goal.join(','))}path.reverse();let signs=path.slice(1).map(([b,c],i)=>c-2*b+path[i][0]);console.log({length:signs.length,signs:signs.map(x=>x>0?'+':'-').join(''),positions:[path[0][0],...path.map(x=>x[1])],new:[...new Set(path.flat().filter(x=>!old.has(x)))],net:signs.reduce((a,b)=>a+b,0)});
function counts(A,rt,N){let v=graph(Array.from({length:Math.max(...A)+1},(_,i)=>A.includes(i))),f=v.F,r=v.C.findIndex(j=>v.states[j][0]===rt&&v.states[j][1]===rt),w=Array(f.length).fill(0n);w[r]=1n;let a=[1n];for(let n=1;n<=N;n++){w=f.map(E=>E.reduce((c,j)=>c+w[j],0n));if(n%4===0)a.push(w[r])}return a}
let a=counts(S0,0,64),b=counts(S,49,64);console.log(a.map((v,i)=>[4*i,String(v),String(b[i]),String(b[i]-v)]))
}