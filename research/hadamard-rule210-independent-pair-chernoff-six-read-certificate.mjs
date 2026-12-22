// Exact grid lower bounds for the single-pair Chernoff coefficient.
function atoms(a,b){let D=12n*4n**BigInt(Math.max(a,b)-1),Q=4n**BigInt(Math.max(a,b)-a),R=4n**BigInt(Math.max(a,b)-b),U=D/12n;
return {D,A:[[2n*U+Q,2n*U+R],[Q+2n*R,2n*Q+R],[2n*U+Q,2n*Q+R],[Q+2n*R,2n*U+R],[2n*(U-Q),4n*(U-Q)],[4n*(U-R),2n*(U-R)]].filter(([p,q])=>p&&q)}}
const S=1000000n,U6=733087n,Linf=638070n,N=100;
const sq2lo=1414213n,sq2hi=1414214n,sq11hi=3316625n;
if(sq2lo**2n>=2n*S*S||sq2hi**2n<=2n*S*S||sq11hi**2n<=11n*S*S)throw Error('sqrt bounds');
if(10n*sq2hi+6n*S+sq11hi>=32n*U6||S+2n*sq2lo<=6n*Linf)throw Error('B bounds');
if(Linf**6n*S**3n<=U6**9n)throw Error('large budget bound');
function lower(a,b){let {D,A}=atoms(a,b),H=[];
 for(let i=0;i<=N;i++){H[i]=A.map(([p,q])=>{
   let z=Number(S)*Math.exp((i*Math.log(Number(p))+(N-i)*Math.log(Number(q)))/N)/Number(D);
   let l=BigInt(Math.max(0,Math.floor(z)-1));
   if((l*D)**BigInt(N)>S**BigInt(N)*p**BigInt(i)*q**BigInt(N-i))throw Error('root certificate');
   return l});
 }
 let L=S;for(let i=0;i<N;i++){let c=H[i].reduce((s,z,j)=>s+(z<H[i+1][j]?z:H[i+1][j]),0n);if(c<L)L=c}
 return L
}
let rows=[];for(let m=2;m<=8;m++){for(let a=1;a<m;a++){if(m===6&&a===3)continue;let L=lower(a,m-a);
// L/S > (U6/S)^(m/6), clear both denominators.
if(L**6n*S**BigInt(m)<=U6**BigInt(m)*S**6n)throw Error('need tighter grid at '+m+','+a);
rows.push({a,b:m-a,lower:String(L),ratioBound:-Math.log(Number(L)/Number(S))/m})
}}
console.log({rows,N,certifiedOptimum:"3+3 reads on each independent pair"});
