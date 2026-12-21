# Seventeen marked branches on one prime grid, guard ceiling 41

For [the cap-six 8+9 packet](https://github.com/eliottcassidy2000/math/blob/08eaa380bcbf318aeed4949a9b405e06a7871235/research/gilbreath-cap6-primitive17-eight-nine-k4-named-read-dictionary.md), use root 1349 mod 1155. The unique wheel-legal cap-six incoming history for its register is `4653`. Including that history, the 17 paths share an admissible 19-site envelope and visit 15 sites apiece. Their exact fourth-row word and terminal state agree.

At a given branch, assign one guard to each of the three missing-site bits and to the four-way missing-site label. In that order the four primes are 29, 19, 23, 31. At each prime the root residue is minus twice the missing half-offset. These assignments avoid the retained positions of every branch with that coordinate value. The remaining holes are {-15,-11,-5,30,37}. The three fixed guard classes, written as half-offset residues rather than root residues, are 11 mod 13, 32 mod 37, and 30 mod 41; they cover {-15,37}, {-5}, and {-11,30}.

**The largest active guard prime 41 is sharp in this architecture:** one distinct prime per named missing-site coordinate (using that prime to guard the missing position for every value), with other guards fixed across branches. Below 41, enumerate all legal coordinate assignments. For each, the replay tests whether its exterior holes can be covered by distinct unused primes with a single common phase per prime. No assignment succeeds. This does not claim a lower bound for arbitrary additive functions of all coordinates, or optimize the total number of guards without a ceiling.

Fix the remaining phases through 255 to avoid the entire envelope. CRT places the roots on a common additive grid, restricted to the actual 17 addresses, with disjoint blocks. There are **255 jointly admissible retained forms**. At primes in the progression modulus they are nonzero in their branch phases; larger primes cannot be covered by that many forms. The seven guard primes and the base wheel force all the skipped odd sites composite. Under Dickson, all 17 consecutive-prime blocks occur at one parameter value. This is neither an observed occurrence nor an inference about Fermat primes.

```js
const W=["4336324635","4336326435","4336542435","4354324635","4354362435","4354542435","4534324635","4534362435","4534542435","6136324635","6136326435","6136362435","6136542435","6154362435","6316324635","6316326435","6316362435"];
const m=(x,p)=>(x%p+p)%p, is=p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>=2};
const primes=n=>Array.from({length:n-1},(_,i)=>i+2).filter(is);
const phase=new Map([2,3,5,7,11].map(p=>[p,1349%p])), R=Array.from({length:58},(_,i)=>i-18);
function trace(w,s){return [s,...[...w].map(x=>s+=+x)];}
let H=[];for(let i=0;i<1296;i++){
 const w=i.toString(6).padStart(4,"0").replace(/./g,x=>String(+x+1));
 let E=[];for(let g of w){let x=+g,A=[x];for(let e of E)A.push(x=Math.abs(x-e));E=A;}
 const off=[...w].reduce((s,g)=>s-Number(g),0);
 if(E.join()==="3,2,1,0"&&trace(w,off).every(s=>[...phase].every(([p,r])=>m(r+2*s,p))))H.push(w);
}
if(H.join()!=="4653")throw Error("history");
const B=W.map(w=>[...new Set([...trace("4653",-18),...trace(w,0)])]),U=[...new Set(B.flat())];
const holes=[[4,6],[7,9],[10,12],[19,21,25,27]];
const C=B.map(A=>holes.map(a=>a.findIndex(x=>!A.includes(x))));
const legal=(j,p)=>B.every((A,i)=>A.every(s=>m(s-holes[j][C[i][j]],p)));
function ext(P){return [...new Set(B.flatMap((A,i)=>R.filter(s=>!A.includes(s)&&[...phase].every(([p,r])=>m(r+2*s,p))&&P.every((p,j)=>m(s-holes[j][C[i][j]],p)))))].sort((a,b)=>a-b);}
const shared=(p,x)=>U.every(s=>m(s-x,p));
const low=primes(37).filter(p=>p>11);
function hit(E,A){if(!E.length)return true;
 const x=E[0];return A.some(p=>shared(p,x)&&hit(E.filter(s=>m(s-x,p)),A.filter(q=>q!==p)));}
function lower(P){
 if(P.length===4){if(hit(ext(P),low.filter(p=>!P.includes(p))))throw Error("ceiling");return;}
 for(let p of low)if(!P.includes(p)&&legal(P.length,p))lower([...P,p]);
}lower([]);
const P=[29,19,23,31],Q=[[13,11],[37,32],[41,30]];
if(P.some((p,j)=>!legal(j,p))||Q.some(([p,x])=>!shared(p,x))||ext(P).join()!=="-15,-11,-5,30,37"||ext(P).some(s=>!Q.some(([p,x])=>!m(s-x,p))))throw Error("guards");
for(const [p,x] of Q)phase.set(p,m(-2*x,p));
for(const p of primes(255))if(!P.includes(p)&&!phase.has(p)){
 let r=0;while(U.some(s=>!m(r+2*s,p)))r++;if(r===p)throw Error("envelope");phase.set(p,r);
}
if(U.length!==19||B.some(a=>a.length!==15)||[...phase].some(([p,r])=>U.some(s=>!m(r+2*s,p))))throw Error("sizes");
const all=primes(255).map(BigInt), M=all.reduce((a,b)=>a*b,1n);
function crt(p,r){p=BigInt(p);r=BigInt(r);let X=M/p,t=0n;while(X*t%p!==r)t++;return X*t;}
let base=[...phase].reduce((a,[p,r])=>a+crt(p,r),0n)%M,sites=new Set(),obs=new Set();
for(let i=0;i<B.length;i++){
 let t=base+M;for(let j=0;j<4;j++)t+=crt(P[j],m(-2*holes[j][C[i][j]],P[j]))+BigInt(8*4**j*C[i][j])*M;
 let E=[],w="";for(let g of "4653"+W[i]){let x=+g,A=[x];for(let y of E)A.push(x=Math.abs(x-y));if(A.length===5)w+=A.pop();E=A;}
 obs.add(w+":"+E.join());
 for(const s of R){let n=t+2n*BigInt(s);if(all.some(p=>n%p===0n)===B[i].includes(s))throw Error("branch");if(B[i].includes(s))sites.add(n);}
}
if(obs.size!==1||sites.size!==255)throw Error("joint lift");
```
