# A one-step old tape suffices for capped Gilbreath cooling

This strengthens [Hardy's common-stride two-tap certificate](https://github.com/eliottcassidy2000/math/blob/bb7fa20b928e907b8300a2f26e3ebea4fe7ec96b/research/gilbreath-common-dyadic-two-tap-cooling-from-old-tape.md). Denote the old cold bit suffix by X and its age-s suffix by Y_s. Write D=1+S for the Pascal difference operator. Instead of choosing a tape stride from the full forecast horizon, take E=DX, the XOR of just adjacent old cells. Then E=D^(s+1)Y_s. Choose A_s as the *smallest* power of two ≥s+1. For each valid index,
```
(D^(A_s−s−1) E)_j = (Y_s)_j XOR (Y_s)_(j+A_s).
```
Validity means j+A_s−s−1 < length(E); this is exactly the condition that the rightmost endpoint fit in the growing suffix Y_s. The equations are actual two-tap equations, not a guess at boundary carries. Compute their exact minimum implied ones by the same residue-path scan as the earlier proof. Once an interval forces H−1 ones in the old cold portion, every incoming height ≤H has cooled by its end. Advance the cold boundary one past that last driver. The replay also retains the elementary stride-one sparse test as an alternative at each stage.

The forecast horizon never dictates the first stride: ages 0,… use 1,2,4,4,8,8,8,8,… . This is the exact opposite of applying one coarse projection to every age. It does not fix a bound on all future half-gaps or imply that the old cold suffix stays long enough indefinitely.

## Replay

For primes through 30,000, future half-gap cap 32, keeping the same initial seeds and global maximum-height cap, the following count only actual eligible starts (all checked starts satisfy this cap):

| Future appends | Hardy's horizon-clock forecast | Adjacent tape with smallest allowable stride |
|---|---:|---:|
| 8 | 2496 | 2617 |
| 16 | 1476 | 1887 |
| 32 | 0 | 116 |

At horizon 8 the last uncertified start moves from 5881 to 4943; at horizon 16 from 15649 to 11393. There is a distinct, stronger worst-mask method that already forecasts some 32-step starts; these counts improve the **two-tap old-tape** route and are not a claim to beat the exact worst-mask decoder. No future gaps are read by the forecast itself.

```js
function census(N=100000,caps=[16,32,64],Ts=[4,8]){
 const sieve=new Uint8Array(N+1),p=[];for(let n=2;n<=N;n++)if(!sieve[n]){p.push(n);for(let j=n*n;j<=N;j+=n)sieve[j]=1;}
 const stats=Ts.flatMap(T=>caps.map(B=>({T,B,starts:0,cert:0,actual:0,both:0,first:null,lastMiss:null})));
 const A=new Uint32Array(p.length);const pop=i=>{let n=0;while(i){i&=i-1;n++;}return n};let L=0;
 for(let i=2;i<p.length;i++){
   let a=(p[i]-p[i-1])/2,hot=-1,M=1;
   for(let j=0;j<=L;j++){const o=A[j];A[j]=a;M=Math.max(M,a);if(a>1)hot=j;a=Math.abs(a-o);}
   L++;if(A[L-1]>1)throw Error('initial apex');
   const m=hot+1,W=L-m;
   for(const r of stats){
     if(i+r.T>=p.length||!W)continue;r.starts++;
     let eligible=true;for(let j=i+1;j<=i+r.T;j++)if((p[j]-p[j-1])/2>r.B)eligible=false;
     if(eligible)r.actual++;
     const H=Math.max(M,r.B);let P=1;
     let b=0,ok=true,tape=new Uint8Array(Math.max(0,W-P));
     for(let j=0;j<tape.length;j++)tape[j]=A[m+j]^A[m+j+P];
     for(let s=0;s<r.T;s++){
      const gain=2**(1+pop(s))*(H-2)+1;
      let hits=0,k=b;for(;k<tape.length;k++){hits+=tape[k];if(hits>=gain)break;}
      let next=k<tape.length?k+P+s+1:Infinity;
      let stride=1;while(stride<P+s)stride*=2;
      let off=[0];for(let j=1;j<=stride-(P+s);j*=2)if(j&(stride-P-s))off=off.concat(off.map(x=>x+j));
      let ones=0;const phase=new Uint8Array(stride),zero=new Uint32Array(stride).fill(1),one=new Uint32Array(stride);
      for(let l=b;l+stride-P-s<tape.length&&l+stride+1<next;l++){
        let e=0;for(const j of off)e^=tape[l+j];
        const c=l%stride, old=Math.min(zero[c],one[c]);
        phase[c]^=e; if(phase[c])one[c]++;else zero[c]++;
        ones+=Math.min(zero[c],one[c])-old;
        if(ones>=H-1){next=l+stride+1;break;}
      }
      if(!Number.isFinite(next)){ok=false;break;}b=next;
     }
     if(ok){r.cert++;if(eligible)r.both++;if(r.first===null)r.first=p[i];}
     else r.lastMiss=p[i];
   }
 }
 return stats;
}

console.log(census(30000,[32],[8,16,32]));
```
