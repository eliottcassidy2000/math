# All-ratio full-wheel screen through one million: two primes remain

Extend the [51-prime all-ratio census](https://github.com/eliottcassidy2000/math/blob/9b99dbbf40d6115f5fa2732a93b8cbb87037885f/research/littlewood-gilbreath-all-ratio-wheel-minima-51-primes.md) from 250,000 to 1,000,000 for primes where {1,...,8} is an eighth-power transversal. There are 113 new primes, of which **111 are closed** at the exact minimum (p−1)/8−1. The two unresolved primes in this finite scan are **749,297** (ratio 393,173) and **782,297** (ratios 427,542 and 617,574). These are survivors of this screen, not tilings. The fixed-ratio minima proved earlier are unaffected.

A hypothetical smaller bank must tile the exact nonzero complement of all 16 nonzero marked prefix addresses, hence those addresses must have two representatives of each eighth-power class. For the scan, the last eight stem addresses are one full tile. So the first eight must be rainbow. Read them before the last eight, then test only cross-collisions before computing the quotient-log carries. Among 165,057 balanced ratios, at most 30 ratios remain after the carry screen. This count conservatively includes the three ratios at p=961,817 where a guard skips a large carry bank. They are independently excluded by a single character into F_2207. Exact candidate certificates exclude 27 of the 30 ratios: 18 use the wheel field and 9 use auxiliary fields. The most distant one needed here is F_98009 for p=392033.

The certificate rows are (p, C/K mod p, primitive root g, auxiliary characteristic q, image z of g, nonzero stem sum). The verifier checks each such row; a vanishing tile sum and nonvanishing stem sum forbid the exact partition. At the closed primes the known upper bound still follows by dropping the one stem-only tile from a complete tiling at normalized ratio zero. At the two exceptional primes the difference between the elementary counting lower bound and that upper construction is just one arm.

```js

function scan(p){
const m=(p-1)/8,L=new Int32Array(p);let g;
for(g=2;g<p;g++){L.fill(-1);let x=1,i=0;for(;i<p-1&&L[x]<0;i++,x=x*g%p)L[x]=i;if(i===p-1)break;}
const e=[];for(let j=1;j<=8;j++)e[L[j]%8]=L[j];
if(e.length!==8||e.filter(Number.isInteger).length!==8)return null;
const A=Array.from({length:8},(_,r)=>[...Array.from({length:8},(_,c)=>(c+e[(r-c+8)%8]-r)/8),1]);A.push([1,1,1,1,1,1,1,1,0]);
function inv(x,m){let a=x,b=m,v=1,w=0;while(b){const q=Math.floor(a/b);[a,b]=[b,a-q*b];[v,w]=[w,v-q*w];}return a===1?(v%m+m)%m:0;}
let r=m, D=[];
for(let q=2;r>1;q++){
 if(r%q)continue;let u=1;while(r%q===0){r/=q;u*=q;}
 const mod=x=>(x%u+u)%u,B=A.map((a,i)=>[...a, ...Array.from({length:9},(_,j)=>+(i===j))].map(mod));
 let rank=0,piv=[];for(let j=0;j<9;j++){
 const k=B.findIndex((a,i)=>i>=rank&&inv(a[j],u));if(k<0)continue;
 [B[k],B[rank]]=[B[rank],B[k]];const v=inv(B[rank][j],u);B[rank]=B[rank].map(x=>mod(x*v));
 for(let i=0;i<9;i++)if(i!==rank){const f=B[i][j];B[i]=B[i].map((x,k)=>mod(x-f*B[rank][k]));}
 piv.push(j);rank++;
 }
 D.push([u,rank,B.map(a=>a.slice(9)),B.map(a=>a.slice(0,9)),piv]);
}
const votes={};let live=[],n=0;
const seen=new Int32Array(p),sums=new Int32Array(8),b0=Array.from({length:8},(_,j)=>Math.ceil(j/2)-44+17*p);
ratio: for(let c=0;c<p;c++){
 if(c===p-5)continue;
 let mask=0;
 for(let j=0;j<8;j++){const v=((j-16)*c+b0[j])%p;
 if(!v)continue ratio;
 const d=L[v],b=1<<(d&7);
 if(mask&b)continue ratio;mask|=b;seen[v]=c+1;sums[d&7]=d>>>3;
 }
 const dx=p-((c+5)%p);
 for(let j=1,v=dx;j<=8;j++,v=(v+dx)%p){
  if(seen[v]===c+1)continue ratio;
  const d=L[v];sums[d&7]+=d>>>3;
 }

 n++;
 const b=Array.from(sums,t=>m*(m-1)/2-t).concat([m-2]);
 let states=[Array(9).fill(0)],M=1;
 for(const [u,rank,T,B,piv] of D){
  if(!states.length)break;
  const free=Array.from({length:9},(_,i)=>i).filter(i=>!piv.includes(i));
  const q=x=>(x%u+u)%u,br=T.map(a=>q(a.reduce((s,t,j)=>s+t*q(b[j]),0)));
  let ok=true;for(let i=rank;i<9;i++)if(br[i]&&free.every(j=>!B[i][j])){ok=false;break;}
  if(!ok){states=[];break;}if(u**free.length*states.length>512){states=null;break;}
  const good=[],X=Array(9).fill(0),append=j=>{
   if(j<free.length){for(let t=0;t<u;t++){X[free[j]]=t;append(j+1);}return;}
   for(let i=0;i<rank;i++)X[piv[i]]=q(br[i]-free.reduce((s,k)=>s+B[i][k]*X[k],0));
   for(let i=rank;i<9;i++)if(q(br[i]-free.reduce((s,k)=>s+B[i][k]*X[k],0)))return;
   good.push([...X]);
  };append(0);
  const v=inv(M%u,u);states=states.flatMap(A=>good.map(B=>A.map((x,i)=>x+M*q((B[i]-x)*v))));M*=u;
 }
 if(states===null){live.push([c,null]);continue;}
 for(const all of states){
 const sum=all.slice(0,8).reduce((s,x)=>s+x,0);
 votes[(sum+2)/m]=(votes[(sum+2)/m]??0)+1;
 if(sum===m-2)live.push([c,all]);
 }
}
return {p,g,n,ranks:D.map(x=>x.slice(0,2)),votes,live};
}
function pow(x,n,p){let a=1;for(;n;n=Math.floor(n/2),x=x*x%p)if(n%2)a=a*x%p;return a}
function family(H){
const S=new Uint8Array(H);for(let i=2;i*i<H;i++)if(!S[i])for(let j=i*i;j<H;j+=i)S[j]=1;
const Q=[];for(let p=25;p<H;p+=8)if(!S[p]&&new Set(Array.from({length:8},(_,i)=>pow(i+1,(p-1)/8,p))).size===8)Q.push(p);
return Q;
}

const cert=[[338777,120195,3,338777,49819,186477],[381737,353567,3,381737,202583,114951],[392033,107208,3,98009,20241,78637],[394817,208359,3,394817,231858,124710],[400217,237075,3,400217,266573,221628],[416393,378257,3,416393,17447,207521],[522497,8261,5,522497,245119,149431],[563657,421024,3,563657,316827,75126],[595577,2158,3,595577,451055,544328],[596273,486119,3,596273,490093,428722],[618593,1165,3,53,28,9],[680417,596870,3,67,43,41],[684473,658892,3,269,107,122],[684977,372418,3,684977,372350,595198],[727313,192794,3,727313,339750,162548],[761633,634856,3,761633,420185,450424],[774017,669217,3,774017,111400,515950],[794153,759311,3,794153,14235,175304],[803897,344394,3,803897,553990,457108],[855713,497260,3,89,21,30],[914777,138032,3,914777,129624,281526],[940817,752412,3,940817,495425,737418],[961817,22094,3,2207,1712,1122],[961817,26870,3,2207,1712,1909],[961817,512746,3,2207,1712,1065],[977513,104885,3,977513,500339,418431],[998633,57463,3,173,109,150]];
const ans=family(1000000).filter(p=>p>=250000).map(scan);
if(ans.length!==113||ans.reduce((a,b)=>a+b.n,0)!==165057||ans.flatMap(r=>r.live).length!==30)throw Error('scan');
const book=new Set();
for(const [p,c,g,q,z,B] of cert){
 for(let d=2;d*d<=q;d++)if(q%d===0)throw Error('not a field');
 if(z===1||pow(z,p-1,q)!==1)throw Error('character');
 const tab=new Int32Array(p);let x=1,w=1;
 for(let j=0;j<p-1;j++,x=x*g%p,w=w*z%q){if(tab[x])throw Error('root order');tab[x]=w;}
 x=0;const R=[0];for(let j=0;j<16;j++)R.push(x=(x+c+(j<8?1-j%2:5))%p);
 let tile=0;for(let i=1;i<=8;i++)tile+=tab[i];
 const stem=R.slice(0,-1).reduce((a,v)=>a+tab[(v-x+p)%p],0)%q;
 if(tile%q||!stem||stem!==B)throw Error('certificate');book.add(p+':'+c);
}
const rem=ans.flatMap(r=>r.live.map(([c])=>r.p+':'+c)).filter(k=>!book.has(k));
if(String(rem)!=='749297:393173,782297:427542,782297:617574')throw Error(rem);
console.log({closed:111,rem});
```

All claims refer to synthetic full-mask wheels with the shared marked stem, not consecutive-prime realizations.

## Follow-up: all three residual ratios excluded

[Heraclitus's binary support certificates](https://github.com/eliottcassidy2000/math/blob/73cbc9a2eaf59045cb6931161b4cdeff728e0260/research/gilbreath-eighth-power-million-screen-last-three-ratios-exact.md) close the three residual ratios above. Their minimum binary support sizes are 373,832 at 749,297 and 390,111 and 390,289 at 782,297; the putative exact covers would need only 93,660 and 97,785 steps, respectively. Thus all 113 new primes, and the full eighth-power-transversal census below one million when combined with the earlier scan, are now exact. This does not include all possible skipped-level tiling primes.
