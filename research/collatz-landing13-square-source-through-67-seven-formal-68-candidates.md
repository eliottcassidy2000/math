# Landing 13 has no smaller square source through inverse length 67

Use the missed phase x≡1019 mod 512·3^14, floor 27584393904123, and branch-12 forward word 1101101101011. Branch 14 already has a constant odd-prime chord veto at landing 13. On branch 12, **no smaller fresh square rival with a square chord at step 13 exists through inverse length 67**, even without imposing a square chord at step five. At 68, imposing both compatible named square chords at 5 and 13 leaves at most seven candidate tapes after the sieve below. These are not actual witnesses.

Strip any final EE from an even square source, preserving freshness as in the [through-53 proof](https://github.com/eliottcassidy2000/math/blob/43d6a780f8dc3e0e1bafc4da92cd0e8fcd390210/research/collatz-first-thirteen-square-source-through-53-local-global-length-52.md). The odd square must finish OEO. The previous exclusion through 45 applies after stripping. Put w at the start of the final OEO; the target is 8(w+1)<9x+15. Over t remaining reverse steps before OEO, shifted height multiplies by at least (2/3)^t. The affine floor therefore prunes safely on the entire seed half-line; division checks keep the shared seed mark. Through 64 no formal tape passes these necessary tests; at 65,66,67 there is one each, and at 68 there are 25.

Writing q for the landing-13 chord root and r for the square-source root, substitute x=(8192q²−44143)/27875 to obtain Kq²−Mr²=N. At lengths 65,66,67 the respective primes **41,103,7** divide N exactly once and have nonsquare KM, so mod p forces both roots divisible by p. This contradicts the same equation mod p². The three vetoes are distinct and do not use the other chord.

At 68 the step-five square is s²=(28928q²−81837)/27875. Compare both square tests on the same q²-residue; never multiply separate success fractions. Prime tests below 1500, together with five explicit norm witnesses, leave seven tapes. No claim that any of the seven has an integer square source, or that the [depth-64 ordinary shared joins at length 71](https://github.com/eliottcassidy2000/math/blob/f6272cf2e68d526d69b17f6244b103d9492df353/research/collatz-length71-both-double-square-joins-lift-to-depth64-corridor.md) are affected.

```js

const min=27584393904123n,n0=1019n, G=512n*3n**14n;
const P=Array.from({length:100},(_,i)=>3n**BigInt(i)),Q=P.map((_,i)=>2n**BigInt(i));
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const A0=[
 ["1101101101011",[5,10,12,13]],["1101101101101",[5,8,10]]
];
function run(word,keep,Lstart,Llast) {
 let a=1n,b=1n,c=0n,out=[];
 for(let j=1;j<=13;j++){
  const odd=word[j-1]==="1";
  if(odd){a*=3n;c=3n*c+b;}
  b*=2n;
  if(!keep.includes(j))continue;
  for(let L=Lstart;L<=Llast;L++){
   let visits=0,hits=[];
   const R=L-3;
   function go(k,h,C,s){
    visits++;
    const A=a*Q[k],D=b*P[h], t=R-k;
    if((A*n0+C)%gcd(A*G,D)!==0n)return;
    const Z=D*P[t];
    const d=8n*A*Q[t]-9n*Z, v=8n*(C+D)*Q[t]-15n*Z;
    if(d>=0n&&d*min+v>=0n)return;
    if(k===R) {
     const CC=8n*C-7n*D, DD=9n*D, AA=8n*A;
     if((AA*n0+CC)%gcd(AA*G,DD)===0n)hits.push([j,L,h+2,s+"OEO",a.toString(),b.toString(),c.toString(),AA.toString(),CC.toString(),DD.toString()]);
     return;
    }
    if(k||odd)go(k+1,h,2n*C,s+"E");
    if(k||!odd)go(k+1,h+1,2n*C-D,s+"O");
   }
   go(0,0,c,"");
   if(hits.length){out.push({j,L,visits,hits});}
   if(L===Llast&&!hits.length)out.push({j,L,visits,hits});
  }
 }
 return out;
}

const mod=(x,p)=>(x%p+p)%p;

function eq(h){
 const [a,b,c,A,C,D]=h.slice(4).map(BigInt);const v=[A*b,D*(a+b),A*c-(a+b)*C];const g=v.reduce(gcd);return v.map(x=>x/g);
}
function power(a,e,p){let r=1n;for(a=mod(a,p);e;e>>=1n,a=a*a%p)if(e&1n)r=r*a%p;return r;}
function prime(n){for(let i=2;i*i<=n;i++)if(n%i===0)return false;return n>1;}
const ps=Array.from({length:1500},(_,i)=>i).filter(p=>prime(p)&&![2,3,5].includes(p)).map(BigInt);
const boards=ps.map(p=>{let sq=new Set,dom=[];for(let r=0n;r<p;r++)sq.add(r*r%p);for(const q2 of sq)if(sq.has(mod((28928n*q2-81837n)*27875n,p)))dom.push(q2);return [p,sq,dom];});
function screen(h){const [K,M,N]=eq(h);
 for(const p of ps){if(N%p===0n&&N%(p*p)!==0n&&power(K*M,(p-1n)/2n,p)===p-1n)return ['norm',p];}
 for(const [p,sq,Q] of boards)if(!Q.some(q2=>sq.has(mod((K*q2-N)*M,p))))return ['joint',p];
 return ['alive',0n];
}
const extra=[12973n,1094791n,415487899n,2729n,1789n];
if(extra.some(p=>!prime(Number(p))))throw Error('nonprime witness');
function fullScreen(h){const v=screen(h);if(v[0]!=='alive')return v;
 const [a,b,c]=eq(h);
 for(const p of extra)if(c%p===0n&&c%(p*p)!==0n&&power(a*b,(p-1n)/2n,p)===p-1n)return ['extra norm',p];
 return v;
}
const got=run("1101101101011",[13],46,68);
if(got.map(r=>[r.L,r.hits.length].join()).join(';')!=='65,1;66,1;67,1;68,25')throw Error('formal census');
if(got.slice(0,3).map(row=>fullScreen(row.hits[0])[1]).join()!=='41,103,7')throw Error('early norm veto');
if(got[3].hits.filter(h=>fullScreen(h)[0]==='alive').length!==7)throw Error('68 sieve count');

```
