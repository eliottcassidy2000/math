
function gcd(a,b){a=a<0n?-a:a;while(b){[a,b]=[b,a%b]}return a}
function minDFAO(p,N,phase){if(N===0)return 2;let n=N+2,T=Array.from({length:n},(_,i)=>i<N?[2*i<N?2*i:N,2*i+1<N?2*i+1:N+1]:[N,N+1]),o=Array.from({length:n},(_,i)=>i<N?p[i]:(i-N)^phase),c=o.slice();for(;;){let M=new Map(),v=c.map((x,i)=>{let k=x+":"+c[T[i][0]]+":"+c[T[i][1]];if(!M.has(k))M.set(k,M.size);return M.get(k)});if(M.size===new Set(c).size)return M.size;c=v}}
function census(t){let T=[[0,1],[0,1]],o=[0,1],sig=new Set(["0:0:1","1:0:1"]),visited=0,acyclic=0,distinct=0,positive=new Set,all=new Set,example={},m=t+3;
 let N=2**(t+1),pos=Array(N);
 function accept(){visited++;let root=T.length-1,reach=1<<root;for(let j=root;j>=2;j--)if(reach>>j&1){reach|=1<<T[j][0];reach|=1<<T[j][1]}if((reach>>2)!==(1<<t)-1)return;acyclic++;
 // read states for canonical positive addresses; root is after leading1
 let state=new Int8Array(N);state[1]=root;for(let i=1;i<N;i++){if(i>1)state[i]=T[state[i>>1]][i&1];pos[i]=o[state[i]]}
 let last=0;for(let i=1;i<N;i++)if(pos[i]!== (i&1))last=i;
 let p=0n;for(let i=1;i<=last;i++)p|=BigInt(pos[i])<<BigInt(i);let key=last+":"+p;
 if(all.has(key))return;all.add(key);distinct++;
 for(let phase=0;phase<2;phase++)for(let b0=0;b0<2;b0++){
 let start=last+1;if(last===0&&b0===phase)start=0;let x=((start&1)^phase)?1n:2n;
 // integral inverse only; if intermediate is fractional, cannot be a positive integer orbit
 for(let n=start-1;n>=0;n--){let b=n===0?b0:pos[n]^phase;if(b){let u=2n*x-1n;if(u%3n){x=0n;break}x=u/3n}else x*=2n}
 if(x>0n){let k=String(x);positive.add(k);if(!example[k]){
 let a=x,word=[];for(let i=0;i<start;i++){word.push(Number(a&1n));a=(a&1n)?(3n*a+1n)/2n:a/2n}
 let sz=minDFAO(word,start,phase);if(sz>m)throw Error("too big");example[k]={sz,start};
 }}
 }
 }
 function rec(){let k=T.length;if(k===t+2){accept();return}for(let a=0;a<k;a++)for(let b=0;b<k;b++)for(let y=0;y<2;y++){let key=y+":"+a+":"+b;if(sig.has(key))continue;sig.add(key);T.push([a,b]);o.push(y);rec();o.pop();T.pop();sig.delete(key)}}
 if(t===0){ // root can be either persistent state
 for(let i=0;i<2;i++){T.push(T[i]);o.push(o[i]);accept();T.pop();o.pop()} // accept special case below not used
 }else rec();
 return {t,m,visited,acyclic,distinct,positive:[...positive],example};
}
let union=new Set(["1","2","4","8"]);for(let t=1;t<=5;t++){let a=census(t);for(let x of a.positive)union.add(x);console.log({t,m:t+3,visited:a.visited,acyclic:a.acyclic,distinct:a.distinct,positive:a.positive.length,union:union.size,max:[...union].map(BigInt).reduce((a,b)=>a>b?a:b).toString(),newExact:Object.values(a.example).filter(x=>x.sz===t+3).length});if(union.size!==({1:9,2:29,3:88,4:213,5:701})[t])throw Error("count")}

{
function minDFAO(p,N,phase){ // p bits 0..N-1, tail output (n&1)^phase at n>=N; leading zero normalization
 let n=N+2, T=Array.from({length:n},(_,i)=>i<N?[2*i< N?2*i:N,2*i+1<N?2*i+1:N+1]:[N,N+1]),o=Array.from({length:n},(_,i)=>i<N?p[i]:(i-N)^phase);
 if(N===0)return 2;
 // all finite prefix states and tail even/odd are reachable
 let c=o.slice();for(;;){let M=new Map(),v=c.map((x,i)=>{let k=x+":"+c[T[i][0]]+":"+c[T[i][1]];if(!M.has(k))M.set(k,M.size);return M.get(k)});if(M.size===new Set(c).size)return M.size;c=v}
}
function data(x){let p=[],a=x;while(a!==1n&&a!==2n){let b=Number(a&1n);p.push(b);a=b?(3n*a+1n)/2n:a/2n;if(p.length>1000)throw Error("not known")}
 let N=p.length,phase=(a===1n?1:0)^(N&1);while(N>0&&p[N-1]===(((N-1)&1)^phase))N--;p=p.slice(0,N);return {N,phase,p,m:minDFAO(p,N,phase)};
}
function inverse(maxM){let N=2**(maxM-2),seen=new Set([1n,2n]),front=[1n,2n],cnt={},pos={},examples={},peak=0,levels=[2];
 for(let depth=0;depth<=N;depth++){let next=[];for(let x of front){let z=data(x);if(z.m<=maxM){cnt[z.m]=(cnt[z.m]||0)+1;(pos[z.m]??=[]).push(String(x));}
 for(let y of [2n*x,...(x%3n===2n?[(2n*x-1n)/3n]:[])])if(y>0n&&!seen.has(y)){seen.add(y);next.push(y)}}
 if(depth===N)break;front=next;peak=Math.max(peak,front.length);levels.push(front.length);}
 return {maxM,N,levels,visited:levels.reduce((a,b)=>a+b,0),cnt,pos,peak};}
for(let m=3;m<=7;m++){let z=inverse(m);console.log({m,visited:z.visited,levels:z.levels,cnt:z.cnt,tot:Object.values(z.cnt).reduce((a,b)=>a+b,0),max:Object.values(z.pos).flat().map(BigInt).reduce((a,b)=>a>b?a:b).toString(),list7:m===7?z.pos[7]:undefined});if(Object.values(z.cnt).reduce((a,b)=>a+b,0)!==({3:4,4:9,5:29,6:88,7:213})[m])throw Error("inverse count")}
}
