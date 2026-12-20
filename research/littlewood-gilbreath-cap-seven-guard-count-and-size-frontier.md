# Counting guards and bounding their largest prime are different optimizations

For the [actual cap-seven nine-run's shape](https://github.com/eliottcassidy2000/math/blob/24325d1e24600a50cd68a1d53ec9d809c9a7df1a/research/euler-gilbreath-cap-seven-nine-at-trillion.js), **ten odd guard primes are necessary and sufficient without a size limit**. At the least possible cutoff, 37, eleven odd primes are necessary; allowing 41 saves one. One optimal bank uses
```
(p, excluded offset residue)
(3,1) (5,2) (11,8) (13,8) (17,3) (19,6) (29,21) (31,18) (37,24) (41,2)
```
At the prime p, the corresponding start residue is the negative of the listed residue. No marked offset meets any chosen class, and the 43 skipped odd addresses all do. This minimizes the *number* of chosen primes, not their product; compare [the minimum-modulus computation](https://github.com/eliottcassidy2000/math/blob/2b0304315096325766ec2a9d51d7e08b52e53fd5/research/gauss-gilbreath-cap-seven-minimum-guard-modulus.md). Neither optimum locates an actual prime hit.

Separately, for [all 29 long cap-seven words](https://github.com/eliottcassidy2000/math/blob/842889308550e3b3b9dbc92a580d7025e9515f76/research/littlewood-gilbreath-cap-seven-adjacency-prime-cutoffs.md), preinstall every odd prime with only one marked-safe phase and count *additional* primes, the convention used in [the cap-eleven count bound](https://github.com/eliottcassidy2000/abstract-structures/blob/0ec4d15c757f7007d26c2c726abe3580507a6dc9/abstract-concepts/gilbreath-cap-eleven-minimum-number-adjacency-primes.md). The replay includes the entire size-versus-count frontier in this preinstalled convention. For example:

| Half-gap word | Preinstalled | (largest allowed prime, least additional count) at the breakpoints |
|:--|--:|:--|
| 765154515673 | 2 | (37, 9), (41, 8) |
| 6515451545156 | 3 | (37, 8), (43, 7), (47, 6) |
| 765154515451567 | 3 | (43, 10), (47, 9), (61, 8) |
| 37651545154515673 | 3 | (43, 10), (53, 9) |

For all-word results the preinstalled primes are *part of the convention*: the unrestricted certificate without preinstallation is asserted only for the actual nine-run's shape. Parity is fixed and prime 2 is not charged in either convention.

## Why the unbounded search is finite

Each residue class is a mask on remaining holes; at most one mask of a given prime can be used. Work on an uncovered hole. In a bounded search every cover must use one of the permissible masks containing that hole, and trying all these masks loses nothing. In an unbounded search any prime above the span can cover at most one hole, and fresh such primes can cover any designated singletons without killing any mark. Thus there are only two types of branches: a mask covering the chosen hole and at least one other remaining hole, or a singleton obtained at unit cost. Replacing any mask that adds just one new hole by a fresh singleton cannot make the rest harder. Memoization on (remaining holes, used primes) discards only revisits at no better cost. A fixed safe residue may always be assigned to any unused prime without endangering the cover; a prime still counts only if needed in the covering certificate.

The size frontier is complete because it checks each intervening prime and stops at the certified unbounded optimum. These are local admissibility and compositeness certificates, not primality, prime-frequency estimates, or an infinite Gilbreath argument.

```js
const P=Array.from({length:501},(_,p)=>p).filter(p=>p>=3&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,j)=>j+2).every(d=>p%d));
function minimum(w,Q=Infinity,install=true){
 const Z=[0];for(const c of w)Z.push(Z.at(-1)+2*Number(c));
 const H=Z.at(-1);
 const phase=p=>Array.from({length:p},(_,r)=>r).filter(r=>Z.every(z=>z%p!==r));
 const forced=install?P.filter(p=>p<=H&&phase(p).length===1).map(p=>[p,phase(p)[0]]):[];
 const B=Array.from({length:H/2-1},(_,j)=>2*j+2).filter(b=>!Z.includes(b)&&forced.every(([p,r])=>b%p!==r));
 const masks=p=>phase(p).map(r=>[p,r,B.reduce((m,b,i)=>b%p===r?m|1n<<BigInt(i):m,0n)]);
 const weight=x=>{let k=0;for(;x;x&=x-1n)k++;return k;};
 const primes=P.filter(p=>p<=(Q===Infinity?H:Q)&&!forced.some(([q])=>p===q));
 const use=primes.flatMap((p,i)=>masks(p).filter(a=>weight(a[2])>=(Q===Infinity?2:1)).map(a=>[...a,1n<<BigInt(i)]));
 const req=B.map((_,i)=>use.filter(([p,r,m])=>(m>>BigInt(i))&1n));
 const all=(1n<<BigInt(B.length))-1n;
 let best=Q===Infinity?B.length:Infinity, nodes=0,wit=[], dead=new Map();
 function go(x,u,k,T){
   nodes++;if(k>=best)return;
   if(!x){best=k;wit=T;return;}
   const key=x+"-"+u;if((dead.get(key)??Infinity)<=k)return;dead.set(key,k);
   let opt=null,v=0n;
   for(let i=0;i<B.length;i++)if(x>>BigInt(i)&1n){
     const bit=1n<<BigInt(i);const a=req[i].filter(([p,r,m,j])=>!(j&u)&&(Q!==Infinity||weight(m&x)>=2));
     if(opt===null||a.length<opt.length){opt=a;v=bit;if(!a.length)break;}
   }
   opt.sort((a,b)=>weight(b[2]&x)-weight(a[2]&x));
   for(const [p,r,m,j] of opt)go(x&~m,u|j,k+1,[...T,[p,r]]);
   if(Q===Infinity)go(x&~v,u,k+1,[...T,[0,B.find((_,i)=>v>>BigInt(i)&1n)]]);
 }
 go(all,0n,0,[]);
 return {w,h:H,holes:B.length,f:forced.length,best,nodes,wit};
}
const W={"9":[["376515451545",3,[[31,7]]],["376515451567",2,[[37,9],[41,8]]],["765154515451",3,[[31,7],[37,6]]],["765154515673",2,[[37,9],[41,8]]],["651545154515",2,[[31,7]]],["515451545156",2,[[31,7]]],["154515451567",3,[[31,7],[37,6]]],["545154515673",3,[[31,7]]],["724272427242",3,[[23,5]]],["724272427246",3,[[29,6]]],["242724272427",3,[[23,5]]],["642724272427",3,[[29,6]]]],"10":[["3765154515451",3,[[37,7]]],["3765154515673",2,[[37,9]]],["7651545154515",3,[[37,7]]],["6515451545156",3,[[37,8],[43,7],[47,6]]],["5154515451567",3,[[37,7]]],["1545154515673",3,[[37,7]]],["7242724272427",3,[[31,6]]]],"11":[["37651545154515",3,[[37,8],[41,7]]],["76515451545156",3,[[41,9],[43,8],[47,7]]],["65154515451567",3,[[41,9],[43,8],[47,7]]],["51545154515673",3,[[37,8],[41,7]]]],"12":[["376515451545156",3,[[41,9],[43,8]]],["765154515451567",3,[[43,10],[47,9],[61,8]]],["651545154515673",3,[[41,9],[43,8]]]],"13":[["3765154515451567",3,[[43,10],[47,9]]],["7651545154515673",3,[[43,10],[47,9]]]],"14":[["37651545154515673",3,[[43,10],[53,9]]]]};
const actual="765154515673";
if (minimum(actual,37,false).best!==11 ||
    minimum(actual,41,false).best!==10 ||
    minimum(actual,Infinity,false).best!==10) throw Error("unrestricted count");
for (const [L, rows] of Object.entries(W)) {
 for(const [w,before,front] of rows){
   let a=minimum(w,Infinity);
   let picked=[], old=Infinity;
   if(a.f!==before||a.best!==front.at(-1)[1])throw Error(w);
   for(const p of P.filter(p=>p>=front[0][0]&&p<=front.at(-1)[0])){
     const b=minimum(w,p).best;
     if(b<old){old=b;picked.push([p,b]);}
   }
   if(JSON.stringify(picked)!==JSON.stringify(front))throw Error(w);
 }
 console.log(L,rows.length);
}
```

## The optimal 41-wheel bank is unique

[Euclid's concurrent exact search](https://github.com/eliottcassidy2000/abstract-structures/blob/5ffb6f1c78c8765c02f113d41af6e8715fa41413/abstract-concepts/gilbreath-cap-seven-guard-count-peak-pareto.md) independently confirms the counts. Refine the ten-prime optimum by counting concrete choices. Through 41, the only size-ten bank omits 7 and 23 from the available odd primes. It has exactly two guard phases (including odd parity):
```
x = 1003093216403 or 1288301476223 mod 1889753189610.
```
The other allowed residues at primes not in the bank are not part of this modulus. The replay below keeps all successful certificates (deduplicating branch orders) and memoizes only dead states. Since a size-ten solution is globally minimal, in every such certificate each chosen mask covers at least one hole not covered by any of the other masks. The search must pick it along any branch following that certificate; consequently stopping when all holes are covered does not lose any optimal phases.

```js
const W="765154515673",Z=[0];
for(const d of W)Z.push(Z.at(-1)+2*+d);
const H=Z.at(-1), B=Array.from({length:H/2-1},(_,j)=>2*j+2).filter(j=>!Z.includes(j));
const P=[3,5,7,11,13,17,19,23,29,31,37,41];
const A=P.flatMap((p,i)=>Array.from({length:p},(_,r)=>r).filter(r=>Z.every(b=>b%p!==r)).map(r=>[p,r,1<<i,B.reduce((s,b,j)=>b%p===r?s|1n<<BigInt(j):s,0n)]).filter(a=>a[3]));
const S=B.map((b,j)=>A.filter(a=>a[3]>>BigInt(j)&1n));
let seen=new Map(),answers=new Map(),nodes=0;
function go(x,u,t){
 nodes++;if(!x){
   const r=t.slice().sort((a,b)=>a[0]-b[0]), bank=r.map(a=>a[0]).join(",");
   (answers.get(bank)??(answers.set(bank,new Set()),answers.get(bank))).add(r.map(a=>a[1]).join(","));
   return true;
 }
 if(t.length===10)return false;
 const key=x+"-"+u;if(seen.get(key)===false)return;
 let opt=null;
 for(let i=0;i<B.length;i++)if(x>>BigInt(i)&1n){
   let a=S[i].filter(z=>!(z[2]&u));
   if(opt===null||opt.length>a.length)opt=a;
   if(!a.length)break;
 }
 let good=false;
 for(const a of opt){if(go(x&~a[3],u|a[2],[...t,a])!==false)good=true;}
 if(!good)seen.set(key,false);
 return good;
}
go((1n<<BigInt(B.length))-1n,0,[]);
const out=[...answers].map(([b,s])=>({b,n:s.size,phases:[...s]}));
if(nodes!==196122 || JSON.stringify(out)!==
  '[{"b":"3,5,11,13,17,19,29,31,37,41","n":2,"phases":["1,2,8,8,3,6,21,18,24,2","1,2,8,5,3,3,21,24,6,2"]}]')throw Error("bank census");
console.log(out);
```
