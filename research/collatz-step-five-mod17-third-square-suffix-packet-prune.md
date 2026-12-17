# Collatz step five: when mod 17 vetoes a whole inverse packet

[The four marked phases of the shortest square rival](https://github.com/eliottcassidy2000/math/blob/7faa85abfa39085b0d4e4ddd5df463faf7bf04aa/research/collatz-step-five-29-square-rival-four-rays-and-extra-mark-veto.md) exclude a third square, n+z, at modulus 17. The same prime also gives a pre-Pell suffix prune for longer words, but its unmarked reach is much narrower. This is an exact local screen, not a new global Collatz bound.

Write the step-five seed and landing as n and y, with y=(81n+85)/32 and square chord n+y=q². For a fresh inverse word of length L with s odd inverses write z=(81·2^L n+C)/(32·3^s). A fresh word starts with the even inverse. Thus k=1 gives C=170; the two transitions are C→2C and C→2C−32·3^s (the latter increases s). These formulas are for the positive shortcut.

## The complete local gate at 17

Let Q denote the squares in F17 including zero. The candidate seed set is N={(32q²−85)/113 : q∈F17}. The extra test for z=an+b is whether some n∈N makes z and n+z both elements of Q. Of 16×17 possible (a,b) with a nonzero, the test fails **exactly** for a=−1 and b∉Q. The replay exhausts those 272 cases. For the inverse word, a=−1 iff s≡14L+6 (mod 16), because 3 generates F17* and 2=3^14. In that case n+z is the single constant b, so a whole affine class can fail before finding a Pell phase. The known length-29 marked veto does not follow from this gate: every height-eligible residue packet at that length passes this unmarked 17 test. The marked Pell phase is doing real work.

## Lift the gate from words to suffix packets

Let D(h,r) be the set of possible additions modulo 17 from h further inverse bits containing r odd ones, starting with zero accumulated offset and zero odd count. Starting at D(0,0)={0}, its two transitions into D(h,r) come from 2D(h−1,r) and 2D(h−1,r−1)−32·3^(r−1). Each set has at most 17 states. From prefix (k,s,C), a fixed total L and future odd count r have final offsets 2^(L−k)C+3^s D(L−k,r). Among the final counts s+r still compatible with strict affine contraction, if every count lies in the −1 residue class and every offset gives a nonsquare b, the whole suffix packet is dead. This uses no Pell search and no restriction on dyadic lift beyond the starting chart. The height prune is slope-only; the tabulated counts are for strictly contracting words.

At length 32 this cuts visited nodes from **18,809 to 11,801** with the same 1,086 leaves passing the ordinary inverse integrality necessities and unmarked mod-17 screen. It rejects 631 nonterminal prefixes. For comparison, this particular lookahead finds no internal prune at lengths 29, 37 or 38. Imposing the separate ternary chord-root square condition as well, the mod-17 gate excludes 97 of 232 candidates at length 32, 12 of 17,944 at length 37 and 8,281 of 102,050 at length 38. These remain counts of candidate words, not of actual Pell solutions or proof of a triple-square witness. The generalizable point is to carry a short residue state in the inverse word search, not to expect one prime to remove all longer words.

Archive: [Pell reflection clocks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pell-short-reflection-relations-and-disjoint-dyadic-banks.md) distinguish local norm checks from phase information; [right-edge preimages and addressed audits](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fold-right-edge-preimages-and-addressed-bit-audits.md) distinguish a terminal report from the addressed partial histories it can eliminate.

## Exact replays

```js

const H=38, mod=(x,p)=>(x%p+p)%p,p=17,S=new Set(Array.from({length:p},(_,i)=>i*i%p));
const N=[...S].map(q=>mod((32*q-85)*2,p));
const yes=(a,b)=>N.some(n=>{let z=mod(a*n+b,p);return S.has(z)&&S.has(mod(n+z,p));});
const bad=[];
for(let a=1;a<p;a++)for(let b=0;b<p;b++)if(!yes(a,b))bad.push([a,b]);
if(JSON.stringify(bad)!==JSON.stringify([3,5,6,7,10,11,12,14].map(b=>[16,b])))throw Error("mod17 table");
const P=Array.from({length:H+1},(_,i)=>3n**BigInt(i)), Q=P.map((_,i)=>2n**BigInt(i));
const v=P.map(q=>Number(q%17n)), w=Q.map(q=>Number(q%17n));
const T=[[new Set([0])]];
for(let h=1;h<=H;h++)T.push(Array.from({length:h+1},(_,r)=>new Set([...(T[h-1][r]??[])].map(x=>mod(2*x,p)).concat([...(T[h-1][r-1]??[])].map(x=>mod(2*x-32*v[r-1],p))))));
const counts=[];
for(const L of [29,32,37,38]){
  function walk(use){
   let nodes=0,rej=0,nonLeaf=0,pass=0;
   function rec(k,s,C){
     nodes++;if(81n*Q[L]>=32n*P[s+L-k]||C%P[Math.min(4,s)])return;
     const h=L-k;let t=s;while(81n*Q[L]>=32n*P[t])t++;
     function possible(){
       for(let e=t;e<=s+h;e++){
        if(mod(e-(14*L+6),16)!==0)return true;
        const inv=Array.from({length:17},(_,i)=>i).find(i=>32*v[e]*i%17===1),c=Number(C%17n);
        if([...T[h][e-s]].some(d=>S.has(mod((w[h]*c+v[s]*d)*inv,17))))return true;
       }return false;
     }
     if((use||k===L)&&!possible()){rej++;if(h)nonLeaf++;return;}
     if(k===L){pass++;return;}
     rec(k+1,s,2n*C);rec(k+1,s+1,2n*C-32n*P[s]);
   }
   rec(1,0,170n);
   return [nodes,rej,nonLeaf,pass];
  }
  const a=walk(false),b=walk(true);if(a[3]!==b[3])throw Error("prune invalid");counts.push([L,a,b]);
}
if(JSON.stringify(counts)!=="[[29,[2455,0,0,192],[2455,0,0,192]],[32,[18809,730,0,1086],[11801,733,631,1086]],[37,[830659,168,0,104344],[830659,168,0,104344]],[38,[3565279,47593,0,472139],[3565279,47593,0,472139]]]")throw Error("packet census");
console.log(counts);
```

The extended leaf audit below also tries other odd primes. The tabulated mod-17 counts are taken before applying those additional screens.

```js
const H=38,P=Array.from({length:H+2},(_,i)=>3n**BigInt(i)),Q=P.map((_,i)=>2n**BigInt(i));
const mod=(a,b)=>(a%b+b)%b;
function inv(a,m){let u=0n,v=1n,x=m,y=mod(a,m);while(y){let q=x/y;[x,y]=[y,x-q*y];[u,v]=[v,u-q*v]}return mod(u,m)}
const J=Q.map(a=>P.map(m=>m===1n?0n:inv(a,m)));

const primes=[5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127];
const B=primes.map(p=>{const pp=BigInt(p),A=Array.from({length:p},(_,i)=>(i*i)%p),S=new Set(A), ns=p===113?Array.from({length:p},(_,i)=>i):[...new Set(A.map(x=>Number(mod((32n*BigInt(x)-85n)*inv(113n,pp),pp))))];return {p,pp,S,ns,I:P.map(x=>Number(inv(32n*x,pp))),V:Q.map(x=>Number(81n*x%pp))};});
const out=[];
for(let L=24;L<=H;L++){
 let tot=0,v17=0,pass=0,Z={},ls=[];
 function rec(k,s,C,w=''){
  if(81n*Q[L]>=32n*P[s+L-k]||C%P[Math.min(4,s)])return;
  if(k===L){
   let d=Math.max(0,s-4),m=P[d],r=d?mod(-C/P[4]*J[k][d],m):0n;
   let z=mod((113n*r+85n)*inv(32n,m),m),v=0;
   while(z&&z%3n===0n){z/=3n;v++;}
   if(z&&(v%2||z%3n!==1n))return;
   tot++;
   // Seed is 3 mod 8. An even square z is 0 or 4, so n+z would be 3 or 7. Thus z is odd. Odd n+z is not required: n+z is 4 mod 8.
   function ok(b){const {p,pp,S,ns,I,V}=b,cc=Number(mod(C,pp));return ns.some(n=>{const z=((V[k]*n+cc)*I[s])%p;return S.has(z)&&S.has((n+z)%p);});}
   if(!ok(B[4])){v17++;return;}
   const veto=B.find(b=>!ok(b));if(veto){Z[veto.p]=(Z[veto.p]??0)+1;return;}
   pass++;if(ls.length<20)ls.push([w,s,String(C),String(r)]);
   return;
  }
  rec(k+1,s,2n*C,w+'0');rec(k+1,s+1,2n*C-32n*P[s],w+'1');
 }
 rec(1,0,170n,'0');out.push([L,tot,v17,pass,Z,ls]);
}
if(JSON.stringify(out.filter(a=>[32,37,38].includes(a[0])).map(a=>a.slice(0,3)))!==JSON.stringify([[32,232,97],[37,17944,12],[38,102050,8281]]))throw Error("leaf census");
console.log(out.map(a=>a.slice(0,5)));
```
