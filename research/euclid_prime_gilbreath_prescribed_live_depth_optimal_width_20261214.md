# An invisible comparison at any prescribed depth, with optimal window length

**Conditional result.** For every modulus M≥1 and depth d≥1, Dickson's conjecture implies infinitely many pairs of d+4 consecutive odd primes with the same ordered residue word mod M and different apices 2 and 0. Their penultimate rows are (2,2) and (0,2) and the only differing live odd comparison is at depth d, offset 0. This width is minimal with such a cap. The integer construction and its local admissibility are unconditional; simultaneous primality is not.

Input: [Lovelace's five-prime seed](https://github.com/eliottcassidy2000/math/commit/4d9b19e6e942f69c69c9c9091655beb768c294bc), [Noether's six-prime example](https://github.com/eliottcassidy2000/abstract-structures/commit/57fc17a794b9201ff3713c9dc0e53e2a5f1698b8), and [the seven-prime late example](https://github.com/eliottcassidy2000/math/commit/3ff13bf56f10d3602415526eacdd6ed006a154b7).

## Push the differing sign down by antidifferencing

Choose L divisible by 4M and every prime ≤2(d+4). Put x=L/2−1. Start from four-half-gap seeds
```
A=(c+2,c+x+2,c,c+x), C=(c+2+L,c+x+2,c,c+x)
```
with c>0 chosen below. Their first absolute differences are (x,x+2,x) and (x+2,x+2,x). Only the left signed comparison flips, and it is odd because x is odd. At the next fold both outputs are even, giving the penultimate pair (2,2) or (0,2).

Let Δ be the signed forward difference. Length-(d+3) raw half-gap rows G,G' are determined by Δ^(d−1)G=A, Δ^(d−1)G'=C, and the same positive boundary coefficients a_r=(Δ^(r−1)G)_0 for 1≤r<d. Forward summation starting at each positive coefficient makes every earlier signed forward difference positive. Each earlier pair of rows remains congruent mod L, so all earlier signed corrections agree. The seed's first comparison is now at depth d, offset 0, hence live. Later comparisons are even. With w prime sites, the apex is at depth w−2; both comparisons producing a capped penultimate row at depth w−3 and an even apex at depth w−2 are even. Thus a differing odd comparison must have depth at most w−4. This proves the asserted minimal width.

## Admissibility via two small-prime exceptions

Half the i-th prime offset, i=0,…,d+3, is
```
F(i)=Σ_(1≤r<d) a_r binom(i,r)+Σ_(0≤r≤3) (Δ^r A)_0 binom(i,d+r).
```
For the second window replace A by C. The two sets of offsets agree mod L entry by entry. At any odd prime p dividing L the seed reduces to the progression c+2−i, so the final sum reduces to (c+2)binom(i,d)−binom(i,d+1).

At each p≥7 up to 2(d+4), take all a_r≡0: the first d offsets vanish and the remaining four occupy at most four more residues. At p=5 take all a_r≡0 and c≡−2; i=d now also vanishes, leaving at most four residues altogether. At p=3 use the table, with all other a_r zero:
```
d mod 9             c mod 3   a_2 mod 3   half-offset residues
1,2,4,5,7,8            1          0          {0,2}
3                       1          2          {0,2}
0,6                     2          1          {0,1}
```
For d≤2 omit a_2. To check the table note that for i<d the only possible term is a_2 binom(i,2). For i=d+s with 0≤s≤3 use binom(d+s,s), binom(d+s,s−1), and binom(d+s,2), all determined modulo 3 by d mod 9. The different residue prescriptions combine by CRT with positivity. Multiplication by 2 does not affect admissibility at odd primes, and all actual offsets are even.

Shift the second window by a fixed multiple of L greater than the first span. Neither occupancy at small primes nor equality mod M changes. No prime greater than 2(d+4) can be covered by the combined 2(d+4) offsets. At each unwanted even position u interior to either window impose x_0≡−u mod a distinct guard prime larger than the combined span. None of the desired sites is obstructed by these guards; odd intervening offsets are killed by taking x_0 odd. Passing to this CRT progression preserves admissibility of the desired linear forms. [Dickson's conjecture](https://academic.oup.com/imrn/article/2022/5/3561/5896974) supplies all desired primes infinitely often. All guarded positions are composite once the common start is large enough.

## Separate finite check

An unconditional segmented scan through 10^9 found no five-consecutive-odd-prime collision with the cap and opposite apices at moduli 128, 256 or 512. It grouped by full ordered residue word and kept every observed capped apex and live-sign signature, not just one representative gap shape. At width five the only potentially differing odd live signs are at the two rims of the first fold; opposite even apices require exactly one to differ, by the apex's linear mod-4 correction. This check is not an obstruction beyond the cutoff.

## Replays

```js
function C(n,k){if(k<0||k>n)return 0n;let y=1n;for(let j=1;j<=Math.min(k,n-k);j++)y=y*BigInt(n-j+1)/BigInt(j);return y;}
const mod=(x,p)=>(x%p+p)%p, ab=x=>x<0n?-x:x;
function chart(a){let live=[],at=[];const H=a.length-1;let x=a.slice();for(let r=1;r<=H;r++){let z=x.slice(1).map((v,i)=>x[i]-v);for(let j=0;j<z.length;j++)if((j&(H-r))===j)live.push([r,j,z[j]<0n&&mod(z[j],2n)===1n]);x=z.map(ab);if(r===H-1)at=x.slice();}return [x[0],at,live];}
function pack(d,M){
 const pp=[];for(let p=2;p<=2*(d+4);p++)if(pp.every(q=>p%q))pp.push(p);
 const L=pp.reduce((x,p)=>x*BigInt(p),M*4n),q=L/2n-1n;
 const c=d%9===0||d%9===6?7n:13n,z=d%3?0n:d%9===3?2n:1n;
 // c must be 3 mod 5, and c mod 3 must be 2 in cases 0,6; use 8 and 13.
 const cc=c===7n?8n:c;
 const a=[cc+2n,cc+q+2n,cc,cc+q],b=[a[0]+L,...a.slice(1)];
 const proc=(v)=>{
  let w=v.slice(),delta=[];while(w.length){delta.push(w[0]);w=w.slice(1).map((x,i)=>x-w[i]);}
  return Array.from({length:d+4},(_,i)=>{
   let x=0n;for(let r=1;r<d;r++){const Q=pp.filter(p=>p!==3).reduce((u,p)=>u*BigInt(p),1n);let s=r===2?mod(z*Q,3n)*Q:0n;x+=C(i,r)*(L+s);}
   return 2n*delta.reduce((y,x,r)=>y+x*C(i,d+r),x);
  });
 };
 const A=proc(a),B=proc(b),H=((B.at(-1)/L)+1n)*L;
 return [A,B,H,pp];
}
let checks=0;for(let d=1;d<=40;d++)for(const m of [1n,32n,127n,420n]){
 const [a,b,H,pp]=pack(d,m);
 const bH=b.map(x=>x+H);if(a.some((x,i)=>mod(bH[i]-x,m)!==0n))throw Error("wheel");
 for(const p of pp)if(new Set([...a,...bH].map(x=>mod(x,BigInt(p)))).size>=p)throw Error("admissibility "+d+" "+p);
 const [u,v]=[a,b].map(r=>chart(r.slice(1).map((x,i)=>(x-r[i])/2n)));
 if(String(u[0])+String(v[0])!=="02"||String(u[1])+":"+String(v[1])!=="2,2:0,2"||
 String(u[2].filter((c,i)=>c[2]!==v[2][i][2]).map(c=>c.slice(0,2)))!==d+",0")throw Error("chart "+d);
 checks++;
}console.log(checks);
```

The following standalone segmented scan returned {}. Its primality cutoff applies to the last odd prime of each checked window.
```js
const report=console.log;

function scan(end=1_000_000_000,mods=[128,256,512]){
 const bs=1<<21,p0=[];for(let n=3;n*n<=end;n+=2){if(p0.every(p=>p*p>n||n%p))p0.push(n);}
 const buf=new Uint8Array(bs);let a=0,b=0,c=0,d=0,last=0;
 const maps=mods.map(()=>new Map()),found={};
 for(let lo=3;lo<=end;lo+=2*bs){
  buf.fill(0);const hi=Math.min(lo+2*(bs-1),end);
  for(const p of p0){if(p*p>hi)break;let m=Math.max(p*p,Math.ceil(lo/p)*p);if(!(m&1))m+=p;
   for(let j=(m-lo)/2;j<bs&&lo+2*j<=hi;j+=p)buf[j]=1;}
  const lim=Math.floor((hi-lo)/2);
  for(let z=0;z<=lim;z++)if(!buf[z]){
   const e=lo+2*z;
   if(a){
    const g0=(b-a)/2,g1=(c-b)/2,g2=(d-c)/2,g3=(e-d)/2;
    const s0=g0-g1,s1=g1-g2,s2=g2-g3;
    const u0=Math.abs(s0),u1=Math.abs(s1),u2=Math.abs(s2);
    const t0=u0-u1,t1=u1-u2,v0=Math.abs(t0),v1=Math.abs(t1);
    if((v0===0||v0===2)&&(v1===0||v1===2)){
     const res=Math.abs(v0-v1),sg=(x)=>+(x<0&&(x&1)!==0), sig=sg(s0)+2*sg(s2)+4*sg(t0)+8*sg(t1),word=[a,b,c,d,e];
     for(let k=0;k<mods.length;k++){
      const M=mods[k];if(found[M])continue;
      const mask=M-1, key=((((a&mask)*M+(b&mask))*M+(c&mask))*M+(d&mask))*M+(e&mask);
      const val=maps[k].get(key);
      if(!val)maps[k].set(key,{bits:1<<(res/2*16+sig),rows:{[res+':'+sig]:word}});
      else{
       for(let s=0;s<16;s++)if(val.rows[(2-res)+':'+s]){
        const h=s^sig;if(!h||(h&(h-1)))continue;
        found[M]=[val.rows[(2-res)+':'+s],word,h];report([M,found[M]]);break;
       }
       if(!val.rows[res+':'+sig])val.rows[res+':'+sig]=word;
      }
     }
     if(mods.every(m=>found[m]))return found;
    }
   }
   a=b;b=c;c=d;d=e;
  }
  if(lo>last+60_000_000){last=lo;report(["progress",lo,Object.keys(found)]);}
 }
 return found;
}

console.log(scan());
```
