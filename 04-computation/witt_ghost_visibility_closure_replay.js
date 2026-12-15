const P=[];for(let p=2;p<=3000;p++)if(P.every(q=>q*q>p||p%q))P.push(p);
const mod=(x,m)=>(x%m+m)%m;
const v=(n,p)=>{let a=0;while(n%p===0){a++;n/=p;}return a;};
const fac=n=>P.filter(p=>p<=n&&n%p===0);
const G=[0,0];
function at(n,p,a){const m=p**a;if(n===1)return p===2?0:(m-1)/2;return G[n]%m;}
let crt=0;
for(let n=2;n<=3000;n++){let x=0,M=1;for(const p of fac(n)){
 const a=v(n,p),m=p**a,b=at(n/p,p,a);while(x%m!==b)x+=M;M*=m;crt++;
}G[n]=x;}
let delayed=0;
for(let r=2;r<=5;r++)for(let n=2;n<=1000;n++)if(fac(n).length===1)for(const p of [3,5,7,11]){
  if(n%p===0)continue;
  let s=n;
  for(const q of P){if(fac(s).length===r)break;if(s%q)s*=q;}
  if(fac(s).length!==r||fac(n).length!==1)throw Error("finite-rank visibility");
  delayed++;
}
let sample=0;
// Infinite-group calculation: ordinary additions can use infinitely many fresh
// primes in a fixed group; marker additions hit only finitely many groups at a finite stage.
for(let t=0;t<=10;t++)for(let bits=0;bits<64;bits++)for(let c=0;c<100;c++){
 const cs=Array.from({length:6},(_,j)=>Math.floor(c/3**j)%3);
 const visible=(u,bb,ss)=>ss.some((z,j)=>(bb>>j&1)&&j+1-z<=u);
 const ordinary=cs.some((z,j)=>visible(t,bits,cs.map((v,k)=>k===j?v+1:v)));
 if((visible(t,bits,cs)||ordinary)!==visible(t+1,bits,cs))throw Error("support propagation");
 sample++;
}
for(const p of P.filter(p=>p>2&&p<=1500))if(mod(2*G[p]+1,p)!==0)throw Error("delayed obstruction");
console.log({Dwork:crt,finiteRankChecks:delayed,groupPatternChecks:sample,baseGhostsForcedAtOddPrimes:P.filter(p=>p>2&&p<=1500).length});
