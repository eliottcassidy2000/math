const N=2_000_000_000_000, A=[0,2,6,8,12,18,20], B=[0,6,10,12,16,22,24];
const mark=new Uint8Array(Math.ceil(Math.sqrt(N+10000))+1), primes=[];
for(let p=2;p<mark.length;p++)if(!mark[p]){primes.push(p);for(let x=p*p;x<mark.length;x+=p)mark[x]=1;}
function trial(n){if(n<2)return false;for(const p of primes){if(p*p>n)return true;if(n%p===0)return n===p;}throw Error("trial bound");}
function screen(n){
 if(n<2)return false;
 for(const p of [2,3,5,7,11,13,17,19,23,29,31])if(n%p===0)return n===p;
 const N=BigInt(n);let d=N-1n,r=0;while((d&1n)===0n){d>>=1n;r++;}
 for(const a0 of [2n]){let a=a0,u=1n,k=d;while(k){if(k&1n)u=u*a%N;a=a*a%N;k>>=1n;}
 if(u===1n||u===N-1n)continue;let yes=false;for(let j=1;j<r;j++){u=u*u%N;if(u===N-1n){yes=true;break;}}if(!yes)return false;}
 return true; // only a rejection screen, all survivors verified by trial division
}
function occurrences(S){
 const H=[],m=200560490130;
 let residues=[1],M=2;for(const p of [3,5,7,11,13,17,19,23,29,31]){
   const r=[];for(const a of residues)for(let j=0;j<p;j++){const b=a+j*M;if(S.every(x=>(b+x)%p))r.push(b);}
   residues=r;M*=p;
 }
 if(M!==m)throw Error("wheel");
 const filters=primes.filter(p=>p>=37&&p<=397).map(p=>[p,Array.from({length:p},(_,a)=>S.every(x=>(a+x)%p))]);
 const pts=new Set(S), mid=Array.from({length:S.at(-1)/2+1},(_,i)=>2*i).filter(x=>!pts.has(x));
 function test(s,small=false){
   if(!small&&filters.some(([p,w])=>!w[s%p]))return;
   if(!S.every(x=>screen(s+x))||!S.every(x=>trial(s+x)))return;
   if(mid.some(x=>screen(s+x)&&trial(s+x)))return;
   const tail=[], endpoints=[];
   let p=s+S.at(-1);for(let j=0;j<1;j++){let x=p+2;while(!(screen(x)&&trial(x)))x+=2;tail.push((x-p)/2);endpoints.push(x);p=x;}
   H.push({s,tail,endpoints});
 }
 for(let s=3;s<=397;s+=2)test(s,true);
 for(const a of residues)for(let s=a;s<=N;s+=m)if(s>397)test(s);
 return H.sort((a,b)=>a.s-b.s);
}
const temps=[{"j":0,"at":28799042801,"W":[8,6,6,1,8,7],"S":[0,6,10,12,16,22,24,40,52,64,66,82,96],"r":[[2,1],[3,1],[5,1],[7,1],[11,2],[13,3],[17,5],[19,7],[23,11],[29,18],[31,18]],"ratio":267971.3672839506},{"j":1,"at":1630318357,"W":[8,6,6,1,8,19],"S":[0,2,6,8,12,18,20,36,48,60,62,78,116],"r":[[2,1],[3,1],[5,1],[7,1],[11,1],[13,4],[17,6],[19,8],[23,11],[29,19],[31,19]],"ratio":263053.6101973684},{"j":0,"at":58669485221,"W":[14,7,3,5,4,8],"S":[0,6,10,12,16,22,24,52,66,72,82,90,106],"r":[[2,1],[3,1],[5,1],[7,1],[11,3],[13,2],[17,6],[19,8],[23,11],[29,17],[31,19]],"ratio":196000.72916666666},{"j":1,"at":6583681177,"W":[14,7,3,5,4,2],"S":[0,2,6,8,12,18,20,48,62,68,78,86,90],"r":[[2,1],[3,1],[5,1],[7,1],[11,3],[13,3],[17,6],[19,8],[23,11],[29,17],[31,20]],"ratio":124133.79513888889},{"j":1,"at":18426743317,"W":[5,16,3,5,27,12],"S":[0,2,6,8,12,18,20,30,62,68,78,132,156],"r":[[2,1],[3,1],[5,1],[7,1],[11,4],[13,3],[17,7],[19,9],[23,11],[29,17],[31,21]],"ratio":67555.80687830687}];
const out=[];for(const v of temps){const q=occurrences(v.S);const z={...v,found:q};out.push(z);console.log(z);}
if(out.length!==5||out.some(x=>x.found.length))throw Error("targeted census");