// node research/ramanujan_erdos_straus_exact_totient_mass_and_arbitrary_window_20261214.js
const cells = (()=>{
const gcd=(a,b)=>b?gcd(b,a%b):a;const phi=n=>{let f=n;for(let p=2;p<=n;p++)if(n%p===0){f=f/p*(p-1);while(n%p===0)n/=p;}return f};const pr=n=>{for(let d=2;d*d<=n;d++)if(n%d===0)return false;return n>1};
let checks=0,ratio=[];
for(let p=3;p<200;p+=2)if(pr(p)){let pp=BigInt(p),F=pp*(pp-1n)+1n; if(F*(pp-1n)**2n+2n*pp*(pp-1n)**2n!==(pp**3n-1n)*(pp-1n))throw Error(String(p));checks++}
for(let S of [8,16,32]){let max=0,min=Infinity;for(let r of [1,5,17,29,37,53,61,73,89,97]){const H=3*S*S,M=6*H, seen=new Map();let sum=0;
for(let a=1;a<=S;a++)for(let b=1;b<=S;b++)if(gcd(a,b)===1&&gcd(r,a*b)===1){for(let m=H+(((-r-H)%(4*a*b)+4*a*b)%(4*a*b));m<=M;m+=4*a*b){let A=a,B=m,u=1,v=0;while(B){const q=Math.floor(A/B);[A,B]=[B,A% B];[u,v]=[v,u-q*v];}const inv=(u%m+m)%m;const tag=(((-b*inv)%m)+m)%m;const bank=seen.get(m)??new Set();if(bank.has(tag))throw Error('collision');checks++;bank.add(tag);seen.set(m,bank);sum+=1/phi(m);}}
min=Math.min(min,sum);max=Math.max(max,sum);}
ratio.push([S,min,max]);}
return {checks,ratio};
})();
const packets = (()=>{
const gcd=(a,b)=>b?gcd(b,a%b):a;
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true};
const mod=(x,n)=>(x%n+n)%n;
const inv=(x,n)=>{for(let z=1;z<n;z++)if(x*z%n===1)return z;throw Error('inverse')};
const rad=n=>{let a=1;for(let d=2;d<=n;d++)if(n%d===0){a*=d;while(n%d===0)n/=d;}return a};
let roots=0, reps=0;
for(const S of [4,8,16,32]){
  const pairs=[];
  for(let a=1;a<=S;a++)for(let b=1;a*b<=S;b++)if(gcd(a,b)===1&&rad(a*b)===a*b)pairs.push([a,b]);
  for(let m=S*S+1;m<S*S+120;m+=2){
    const tags=new Set();
    for(const [a,b] of pairs)if(gcd(a*b,m)===1){
      let tag=mod(-b*inv(a,m),m);if(tags.has(tag))throw Error('collision');tags.add(tag);roots++;
    }
  }
}
let witness;
outer:for(let p=101;p<50000;p+=4)if(prime(p)){
  for(let m=7;m<=Math.min(200,p-1);m+=4){
    let x=(p+m)/4;
    const qs=[];for(let q=2;q<=x;q++)if(x%q===0&&prime(q))qs.push(q);
    let ordinary=qs.some(q=>{for(let s=1;s*q<=x;s++)if(x%(s*q)===0&&q>s&&mod(4*s*s*q+1,m)===0)return true;return mod(q+1,m)===0||mod(q+p,m)===0||mod(q*p+1,m)===0;});
    if(ordinary)continue;
    for(let a=2;a<=x;a++)for(let b=2;2*a*b<=x;b++)if(x%(a*b)===0&&gcd(a,b)===1&&rad(a*b)===a*b&&m>(a*b)**2)for(let q of qs)if(q>a*b&&x%(q*a*b)===0&&mod(q*a+b,m)===0){
      let P=BigInt(p),X=BigInt(x),M=BigInt(m),B=P*X,D=B*BigInt(q*a)/BigInt(b);
      if(((B+D)%M)||((B+B*B/D)%M))throw Error('integrality');
      const Y=(B+D)/M,Z=(B+B*B/D)/M;
      if(4n*X*Y*Z!==P*(Y*Z+X*Z+X*Y)||Y<=X||Z<=X)throw Error('identity');
      reps++; if(!witness)witness={p,x,m,a,b,q,y:String(Y),z:String(Z)};
      if(reps===20)break outer;
    }
  }
}
return {roots,reps,witness};
})();
if(cells.checks!==564079 || packets.roots!==5012 || packets.reps!==20 || packets.witness.p!==397) throw Error("replay mismatch");
console.log({cells,packets});
