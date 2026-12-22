
function gcd(a,b){while(b){let r=a%b;a=b;b=r}return a}
function pop(x){x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0F0F0F0F)*0x01010101)>>>24}
function g(l){let D=1n;for(let d=1;d<l;d++){let b=BigInt(2*d);D=D*b/gcd(D,b)}let bk=new Set([0n,D/2n]);for(let d=1;d<l;d++){let w=D/BigInt(2*d);for(let j=1;j<d;j++)bk.add(w*BigInt(j))}let br=[...bk].sort((a,b)=>a<b?-1:1),all=l===32?0xffffffff:(2**l-1)>>>0,rows=[];
for(let i=1;i<br.length;i++){let t=br[i]+br[i-1],M=2n*D,ev=[],m=0;for(let j=0;j<l;j++){let p=(BigInt(j)*t)%M;if(p<D)m|=1<<j;ev.push({p:(M-p)%M,j},{p:(3n*D-p)%M,j})}ev.sort((a,b)=>a.p<b.p?-1:a.p>b.p?1:0);let L=[];function add(){let a=m>>>0,b=(all^a)>>>0;L.push(Math.min(a,b))}add();for(let{p,j}of ev){if(p===0n)continue;m^=1<<j;add()}L=[...new Set(L)];let min=Math.min(...L.map(x=>Math.min(pop(x),l-pop(x))));if(min<4)continue;rows.push({L:L.map(x=>[x,pop(x)]),w:br[i]-br[i-1]})}
let sum=0n,okPairs=0;for(let i=0;i<rows.length;i++)for(let j=i;j<rows.length;j++){let good=true;outer:for(let [a,pa]of rows[i].L)for(let[b,pb]of rows[j].L){let r=pop(a&b);if(r<2||pa-r<2||pb-r<2||l-pa-pb+r<2){good=false;break outer}}if(good){sum+=(i===j?1n:2n)*rows[i].w*rows[j].w;okPairs++}}
let num=sum*4n,den=D*D,h=gcd(num,den);return {l,intervals:br.length-1,rows:rows.length,okPairs,num:String(num/h),den:String(den/h),g:Number(num)/Number(den)}}

let vals=[];for(let l=8;l<=30;l++){let r=g(l);vals.push(r);console.log(r)}
function add([a,b],[c,d]){let x=a*d+b*c,y=b*d,h=gcd(x,y);return[x/h,y/h]}
let P=[0n,1n];for(let r of vals)P=add(P,[BigInt(r.num),BigInt(r.den)*BigInt(r.l*(r.l+1))]);let last=vals.at(-1),lo=add(P,[BigInt(last.num),BigInt(last.den)*31n]),hi=add(P,[1n,31n]);for(let l=31;l<=200;l++){let b=BigInt(l-4);hi=add(hi,[-(2n*b-1n),b*b*BigInt(l*(l+1))])}
let scale=10n**12n;console.log('rigorous bracket floor/ceiling',String(lo[0]*scale/lo[1]),String((hi[0]*scale+hi[1]-1n)/hi[1]));

function hist(k,mask){let M=1<<k,hh={};for(let q=1;q<M/2;q+=2){let first=-1,prev=-1,gaps=[];for(let j=0,u=0;j<M;j++,u=(u+q)&(M-1)){if((u&mask)!==0)continue;if(first<0)first=j;else gaps.push(j-prev);prev=j}gaps.push(M+first-prev);let L=Math.max(...gaps.map((x,j)=>x+gaps[(j+1)%gaps.length]));hh[L]=(hh[L]??0)+2}return hh}
function coeff(h,M){return Object.entries(h).reduce((s,[l,c])=>s+c/Number(l),0)/(M/2)}

let best=null;for(let k=2;k<=12;k++){let M=1<<k,b=1<<(k-1),local=null;for(let a=0;a<k-1;a++){let h=hist(k,b|(1<<a)),C=[0n,1n];for(let[l,c]of Object.entries(h))C=add(C,[BigInt(c),BigInt(l)*BigInt(M/2)]);if(!local||C[0]*local.C[1]<local.C[0]*C[1])local={k,a,C};if(!best||C[0]*best.C[1]<best.C[0]*C[1])best={k,a,C};if(C[0]*hi[1]<=hi[0]*C[1])throw Error('unexpected period');}console.log('fixed exact',local.k,local.a,Number(local.C[0])/Number(local.C[1]));}
console.log('minimum over checked periods',best.k,best.a,best.C.map(String));
