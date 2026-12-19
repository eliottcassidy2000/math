# The row-zero-cold shift-five frontier below span seventy

I checked the short-word question raised in [Neményi's shift-five note](https://github.com/eliottcassidy2000/math/blob/81411756328ebc28eafb08341d11621058fc508c/research/gilbreath-row-zero-cold-shift-five-double-seam-cutoff.md), independently of its subsequently withdrawn all-depth claim. Only three admissible words have span at most 68, with marks in columns 0 and 5 both first hot at depth five:

| Half-gaps | Span | First hot heights |
| --- | ---: | --- |
| 1,2,3,4,5,1,2,3,4,5,1 | 62 | 3,3 |
| 1,2,3,4,5,1,2,3,3,1,9 | 68 | 3,3 |
| 1,2,3,4,5,1,2,3,4,3,6 | 68 | 3,2 |

In particular there is no 64- or 66-span wheel candidate. None of the three has all its 12 required primes for starts above 997 through **10^12**. Among smaller starts, only 11 passes the tuple-prime test, and 19 is a prime interloper in all three words. Thus any actual witness with start in that range has span at least 70.

For the unique span-62 word, the **least free composite-guard modulus** is 1,009,470. Its unique residue is **736,061 mod 1,009,470**. This wheel contains 2 and uses odd primes 3,5,7,11,19,23. It forces every intervening site composite once the start exceeds the guard primes. There is no required-prime realization in this guarded class through **10^15**. This does not exclude larger spans or larger starts, nor other residue classes between 10^12 and 10^15.

## Exact replay

The word enumerator deduplicates no wheel lifts because it tracks the forbidden residues as prefix masks, directly enumerating finite words. The start scan lifts only residue classes where all required sites are units; the modular tests subsequently invoked are necessary for prime values. Trial division checks any alleged survivor. For the guard minimization, primes above the span guard at most one site and never hit any required offset when used at such a site. They can be replaced by the smallest distinct primes above the span; the cutoff 200 contains more such primes than omitted odd sites.

```js
function minspan(r,B,C,K,exact=false,sites=[0,3]){
 const q=[3,5,7,11,13,17,19].filter(p=>p<=r+sites.at(-1)+2),L=r+sites.at(-1)+1,T=[],a=[];
 let m=B+1,ans=[],states=0;
 function dfs(s,bits,nlong,e,hits){
  states++;const j=a.length;if(j===L){ans.push([2*s,a.slice(),hits]);return;}
  for(let x=1;x<=C&&s+x+L-j-1<=Math.min(m,B);x++){
   if(nlong+(x>4)>K||sites.includes(j)&&x!==1)continue;
   const u=s+x,b=bits.map((v,k)=>v|1<<(u%q[k]));
   if(b.some((v,k)=>v===(1<<q[k])-1))continue;
   const f=e.slice(),H=hits.slice();let ok=true;
   for(let k=0;k<sites.length;k++){let z=j-sites[k];if(z<0||z>r)continue;
    let b0=x;const a0=e[k],a1=[];
    for(const y of a0){a1.push(b0);b0=Math.abs(y-b0);}a1.push(b0);f[k]=a1;
    if(z>0&&z<r&&b0>1){ok=false;break;}
    if(z===r){if(b0<2||(exact&&k>0&&b0!==H[0])){ok=false;break;}H[k]=b0;}
   }
   if(!ok)continue;a.push(x);dfs(u,b,nlong+ +(x>4),f,H);a.pop();
  }
 }
 dfs(0,q.map(()=>1),0,sites.map(()=>[]),[]);
 return {r,B,C,K,exact,sites,min:ans.length?2*m:null,ans,states};
}

const z=minspan(5,34,34,99,false,[0,5]);
console.log(z.ans);

function search(O,base=1,start=0,X=10**12){
const J=Array.from({length:O.at(-1)/2},(_,i)=>2*i).filter(x=>!O.includes(x));
const plist=[];for(let p=2;p<=997;p++)if(plist.every(q=>p%q))plist.push(p);
let B=base,V=[start];
function masks(p,S){const A=new Uint8Array(p).fill(1);for(let o of S)A[(p-o%p)%p]=0;return A}
for(const p of (base===1?plist.slice(0,10):[13,17,29,31,37])){const A=masks(p,O),R=[];for(let r of V)for(let i=0;i<p;i++){let x=r+B*i;if(A[x%p])R.push(x)}V=R;B*=p;}
V.sort((a,b)=>a-b);
const f=plist.filter(p=>B%p!==0).map(p=>[p,masks(p,O)]);
function prob(x){let n=BigInt(x),d=n-1n,s=0;while(!(d&1n)){d>>=1n;s++;}
 for(let p of [2n,3n,5n,7n]){let v=1n,k=d;for(;k;k>>=1n,p=p*p%n)if(k&1n)v=v*p%n;if(v===1n||v===n-1n)continue;
 let i=1;for(;i<s;i++){v=v*v%n;if(v===n-1n)break}if(i===s)return false;}return true;}
const div=x=>{for(let i=3;i*i<=x;i+=2)if(x%i===0)return i;return 0};
let hits=0,last=0,result=null;
outer: for(let b=0;b<=X;b+=B)for(let r of V){let p=b+r;if(p<=997||p>X)continue;
 if(f.some(([q,A])=>!A[p%q]))continue;if(!O.every(o=>prob(p+o)))continue;
 if(O.some(o=>div(p+o)))continue;hits++;let ds=J.map(o=>div(p+o));if(ds.every(Boolean)){result={p,O,J,ds};break outer}last=p;
}
for(let p=3;p<=997;p+=2)if(O.every(o=>!div(p+o))&&J.every(o=>div(p+o)))text({small:p});text({B,n:V.length,hits,last,result});

const offsets=w=>w.reduce((a,h)=>(a.push(a.at(-1)+2*h),a),[0]);
for(let [s,w] of z.ans)console.log(s,search(offsets(w)));
console.log(search(offsets(z.ans.find(([s])=>s===62)[1]),1009470,736061,10**15));
```
```js

const O=[0,2,6,12,20,30,32,36,42,50,60,62], J=Array.from({length:31},(_,i)=>2*i).filter(x=>!O.includes(x)), full=(1<<J.length)-1;let best=9699691,witness=[],calls=0;
const options=J.map(()=>[]);
for(let p=3;p<=200;p+=2){let ok=true;for(let d=3;d*d<=p;d+=2)if(p%d===0){ok=false;break}if(!ok)continue;
 const residues=[...new Set(J.map(x=>(p-x%p)%p))];
 for(let r of residues){if(O.some(x=>(r+x)%p===0))continue;
   let mask=0;for(let i=0;i<J.length;i++)if((r+J[i])%p===0)mask|=1<<i;
   for(let i=0;i<J.length;i++)if(mask>>i&1)options[i].push([p,r,mask]);
 }}
const seen=new Set();
function go(M,mask,chain){if(mask===full){if(M<best){best=M;witness=chain;}return;}
 if(seen.has(M+":"+mask))return;seen.add(M+":"+mask);calls++;
 let P;
 for(let i=0;i<J.length;i++)if(!(mask>>i&1)){
   const V=[];for(let o of options[i]){if(o[0]*M>=best)break;if(M%o[0])V.push(o);}
   if(!P||V.length<P.length)P=V;if(!P.length)return;
 }
 for(let [p,r,m] of P)go(p*M,m|mask,chain.concat([[p,r]]));
}
go(2,0,[]);let r=1;while(r<best&&!witness.every(([p,s])=>r%p===s))r+=2;
console.log({best,r,witness,calls});

```
