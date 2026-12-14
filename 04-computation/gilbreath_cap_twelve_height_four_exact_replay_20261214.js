// Node.js or any standalone JS engine with BigInt. No packages.
const wheel=(P,cap,row,heat)=>{
const M=P.reduce((a,b)=>a*b,1),B=cap, W=B**row,index=new Int32Array(M*W).fill(-1),st=[];
const good=new Uint8Array(M);for(let r=0;r<M;r++)good[r]=+P.every(p=>r%p);
function digits(k,l){let a=Array(l);for(let i=l-1;i>=0;i--){a[i]=k%B+1;k=Math.floor(k/B);}return a;}
for(let s=0;s<M;s++)if(good[s])for(let k=0;k<W;k++){let d=digits(k,row),r=s;if(d.every(x=>good[r=(r+x)%M])){index[s*W+k]=st.length;st.push([s,k]);}}
const G=st.map(()=>[]),R=st.map(()=>[]),H=[];
const val=a=>{while(a.length>1)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));return a[0];};
for(let i=0;i<st.length;i++){let [s,k]=st[i],w=digits(k,row);let ns=(s+w[0])%M, nk=(k%(W/B))*B;for(let j=0;j<B;j++){let v=index[ns*W+nk+j];if(v<0)continue;let y=val(w.concat(j+1));if(y!==0&&y!==heat)continue;G[i].push([v,y]);R[v].push([i,y]);if(y)H.push([i,v]);}}
function reach(k,which){let got=new Uint8Array(st.length),q=[];for(let e of H){let i=e[k];if(!got[i]){got[i]=1;q.push(i);}}for(let z=0;z<q.length;z++)for(let [i] of which[q[z]])if(!got[i]){got[i]=1;q.push(i);}return {got,q};}
function top(a,F){let deg=new Int32Array(st.length),D=new Int32Array(st.length),q=[];for(let i of a.q)for(let [j] of F[i])if(a.got[j])deg[j]++;for(let j of a.q)if(!deg[j])q.push(j);for(let z=0;z<q.length;z++){let i=q[z];for(let [j] of F[i])if(a.got[j]){D[j]=Math.max(D[j],D[i]+1);if(!--deg[j])q.push(j);}}return{cycles:q.length!==a.q.length,D,size:a.q.length};}
const left=top(reach(0,R),G),right=top(reach(1,G),R);let best=0;for(let [a,b] of H)best=Math.max(best,left.D[a]+right.D[b]+1);return {P,cap,heat,row,st,H,G,R,M,left,right,best,digits};};
const scan=(z,extra,min=0,same=false)=>{const {M,row,cap,heat,st,G,R,best,H,left,right,digits}=z, out=[];
const emit=a=>digits(st[a][1],row)[row-1];
for(let m=best;m+row-1>=min;m--){
 let paths=0,odd=0, words=new Set(),single={};
 function test(t){paths++;let x=0;for(let i=0;i<m;i++)if((i&(m-1-i))===0){let e=G[t[i]].find(([v])=>v===t[i+1]);if(e[1])x^=1;}if(!x)return;odd++;
 let w=digits(st[t[0]][1],row).concat(t.slice(1).map(emit));let s=[0];for(let i of w)s.push(s.at(-1)+i);
 let fail=extra.filter(p=>p<=s.length&&new Set(s.map(x=>x%p)).size===p);
 if(fail.length===1)single[fail[0]]=(single[fail[0]]||0)+1;
 if(!fail.length)words.add(w.join(","));}
 function back(i,t,k,rest){if(!k){forth(t[0],t.slice().reverse(),rest);return;}for(let [j] of R[i])if(left.D[j]>=k-1){t.push(j);back(j,t,k-1,rest);t.pop();}}
 function forth(i,t,k){if(!k){test(t);return;}for(let [j] of G[i])if(right.D[j]>=k-1){t.push(j);forth(j,t,k-1);t.pop();}}
 for(let [a,b] of H)for(let k=0;k<m;k++)if(left.D[a]>=k&&right.D[b]>=m-k-1)back(a,[b,a],k,m-k-1);
 out.push({d:m+row-1,paths,odd,words:[...words],single});if(words.size&&!same)break;
}return out;};
function must(ok,why){if(!ok)throw Error(why);}
function isPrime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
function primeList(n){return Array.from({length:n-1},(_,i)=>i+2).filter(isPrime);}
const g=wheel([3,5,7,11],6,3,4);
must(g.best===32&&!g.left.cycles&&!g.right.cycles,"bad marked DAG");
const full=scan(g,[13,17,19,23,29,31],27,true);
const short=scan(g,[13,17],27,true);
must(full.map(z=>z.d).join()==="34,33,32,31,30,29,28,27","wrong window");
must(full.map(z=>z.paths).join()==="44,204,380,540,728,752,768,748","presentation count");
must(full.map(z=>z.odd).join()==="0,0,200,272,322,558,394,344","parity count");
must(full.map(z=>z.words.length).join()==="0,0,0,0,0,0,0,10","full count");
must(short.map(z=>z.words.length).join()==="0,0,0,0,0,0,0,10","six-prime count");
function apex(w){while(w.length>1)w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));return w[0];}
function offsets(w){let A=[0];for(let x of w)A.push(A.at(-1)+2*x);return A;}
const omissions=[[3,[1,6,6,5,3,4,2,3,1,4,2,1,3,2,2,3,3,2,2,1,1,6,2,5,3,4,4,5,5]],[5,[6,5,6,1,6,5,4,3,2,1,6,5,6,1,2,1,2,1,6,5,4,3,2,1,6,5,6,1,2]],[7,[1,6,6,5,3,4,2,3,1,2,4,3,5,6,4,3,5,4,6,3,5,4,2,3,1,2,4,3,3]],[11,[1,6,5,4,5,4,3,2,1,2,3,4,3,2,1,6,5,4,5,4,3,2,3,4,5,4,5,4,3]],[13,[6,1,2,1,6,5,4,5,4,3,2,1,2,3,4,3,2,1,6,5,4,5,6,1,2,3,4,3,2]],[17,[3,4,5,4,5,4,3,2,1,2,3,4,3,2,1,6,5,4,5,6,1,2,3,4,5,4,5,4,5]]];
for(let [p,w] of omissions){const A=offsets(w);
 must(w.length===29&&w.every(x=>x>=1&&x<=6)&&apex(w)===4,"omission apex");
 for(let q of primeList(A.length))must((new Set(A.map(a=>a%q)).size===q)===(q===p),"omission screen");
}
const primes=primeList(550).filter(p=>p>2);
for(let i=0;primes[i]<=17;i++){
 const dif=Array.from({length:29},(_,j)=>primes[i+j+1]-primes[i+j]);
 must(dif.some(h=>h>12),"small-start depth 28");
}
const small=[];
for(let i=0;primes[i]<=127;i++){
 const h=Array.from({length:28},(_,j)=>(primes[i+j+1]-primes[i+j])/2);
 if(h.every(k=>k<=6)){let a=apex(h);must(a<4,"small-start height 4");small.push([primes[i],a]);}
}
const limit=10n**15n;
function pow(a,n,p){let r=1n;for(;n;n>>=1n,a=a*a%p)if(n&1n)r=r*a%p;return r;}
function screen(w){
 const off=offsets(w);let M=1n,A=[0n];
 for(let p of primeList(127)){
  const P=BigInt(p),allowed=Array.from({length:p},(_,i)=>i).filter(r=>off.every(x=>(x+r)%p));
  if(M>limit){A=A.filter(x=>allowed.includes(Number(x%P)));continue;}
  let m=Number(M%P),inv=1;while(inv*m%p!==1)inv++;
  let B=[];for(let x of A){let r=Number(x%P);for(let a of allowed){let y=x+BigInt((a-r+p)*inv%p)*M;if(y<=limit)B.push(y);}}
  A=B;M*=P;
 }
 A=A.filter(x=>x>127n);
 must(A.every(x=>off.some(h=>pow(2n,x+BigInt(h)-1n,x+BigInt(h))!==1n)),"base-two witness missing");
 return A.length;
}
const words=full.at(-1).words;
const counts=words.map(w=>screen(w.split(",").map(Number)));
must(counts.join()==="72,26,21,293,82,283,104,77,34,38","bounded CRT counts");
console.log(JSON.stringify({stats:full.map(z=>[z.d,z.paths,z.odd,z.words.length]),omissions,small,words,counts}));
