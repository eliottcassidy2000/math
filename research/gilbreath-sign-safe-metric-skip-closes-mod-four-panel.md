# A sign-safe metric skip closes the measured mod-four Gilbreath panel

On the first 8,192 consecutive-prime half-gaps starting at prime 3 and ending at 84,053, the cheap two-row metric skip below certifies all 8,191 later wall cells. It matches the certification count of the [exact shared-source diamond](https://github.com/eliottcassidy2000/math/blob/fa67d5da8ff1ff4804afcf8ad7cb7b63e6b86163/research/heraclitus-gilbreath-exact-two-level-residue-diamond.md), but does not optimize over middle-source values or enumerate breakpoints. The result assumes the true source upper bounds and all measured mod-four colors, including the wall. It makes no assertion about the number of source reads in an anchor or hybrid certificate.

## Bound rather than replace

For the two-row apex h=||a-b|-|b-d||, the reverse triangle inequality gives h <= |a-d|, regardless of signs. More precisely, if b lies outside the interval between a and d, the two distances subtract to the outer distance. If b lies inside, then

    h = |a-d| - 2 min(|a-b|, |b-d|).

At a tie both expressions agree. In ordered-difference coordinates sign choices for (a-b,b-d) have equal signs on the monotone branch and opposite signs on the turning branch, allowing either sign for zero. Given the measured child residues, retain any sign choices compatible modulo M. If the monotone branch is impossible, h=|a-d| and the *apex* residue can legally gate the two outer orientations. Otherwise bound |a-d| by max(U_a-r_d,U_d-r_a), where U_a,U_d are the derived outer upper bounds and r_a,r_d their least nonnegative residues. **Do not gate this latter outer distance by the apex color**: it is an upper bound only, not the value of the apex. If the turning branch is impossible, one can subtract twice the smaller child residue as a further toll. Finally, round the resulting upper bound down to the last height in the actual apex residue class.

Take the minimum of the usual one-row bound and this skip bound at each cell. Each inequality is valid on the genuine fold, so propagating the minimum of their upper caps is sound. In the replay, the optional toll is sound but unnecessary for closing this wall. The skip forgets some feasible-child constraints, unlike the exact diamond; equality of the panel-wide success counts does not imply equality of these observers.

## Replay

The four variants are one-row only, equality skip only, the sign-safe metric skip, and the metric skip with the optional toll. Their respective (certified depths, maximum upper cap) pairs are (4472,13), (4472,13), (8191,1), and (8191,1). The replay tests every derived cap against its true integer fold value. The first two variants are controls, not lower bounds against all uses of an equality shortcut.
```js
function trial(M,K){
 const p=[],sieve=new Uint8Array(90000);
 for(let n=2;p.length<K+2;n++)if(!sieve[n]){p.push(n);for(let j=n*n;j<sieve.length;j+=n)sieve[j]=1;}
 let x=Int16Array.from(p.slice(2).map((v,i)=>(v-p[i+1])/2)),y=x.slice(),z=y.slice();
 const modes=[0,1,2,3],bank=modes.map(()=>[x.slice(),x.slice(),x.slice()]),stats=modes.map(()=>[0,0]);
 const m=M-1;
 for(let t=1;t<K;t++){
  for(let i=0;i<K-t;i++){
   const a=x[i]&m,b=x[i+1]&m,c=(z[i]=Math.abs(x[i]-x[i+1]))&m;
   let A=0,B=0,D=0,opp=false,mono=false;
   if(t>1){
    A=y[i]&m;B=y[i+1]&m;D=y[i+2]&m;
    const e=(A-B)&m,f=(B-D)&m,er=(-e)&m,fr=(-f)&m;
    mono=(a===e&&b===f)||(a===er&&b===fr);
    opp=(a===e&&b===fr)||(a===er&&b===f);
   }
   for(const mode of modes){
    const [u,v,w]=bank[mode];
    let q=Math.max(((a-b)&m)===c?u[i]-b:-1,((b-a)&m)===c?u[i+1]-a:-1);
    if(t>1&&mode){
     let U=Math.max(v[i]-D,v[i+2]-A);
     if(!mono){
       U=Math.max(((A-D)&m)===c?v[i]-D:-1,((D-A)&m)===c?v[i+2]-A:-1);
     }else if(mode===1)U=q;
     else if(mode===3&&!opp)U-=2*Math.min(a,b);
     U-=((U-c)&m);
     q=Math.min(q,U);
    }
    if(q<z[i])throw [M,mode,t,i,q,z[i]];
    w[i]=q;
   }
  }
  [x,y,z]=[z,x,y];
  for(const mode of modes){
    const [u,v,w]=bank[mode];bank[mode]=[w,u,v];stats[mode][0]+=+(w[0]<=1);stats[mode][1]=Math.max(stats[mode][1],w[0]);
  }
 }
 return {M,K,last:p.at(-1),stats};
}
console.log(trial(4,8192));

```
