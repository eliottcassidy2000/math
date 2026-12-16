# A two-moment cap excludes four-missing-block sextics through width 2048

Extend [the width-512 cutoff](https://github.com/eliottcassidy2000/math/blob/3061111a3c466571f441b0f731878a9db82d754e/research/gilbreath-four-missing-blocks-quintic-onset-sextic-cutoff.md). At width 2048 the necessary moment equations have **no** solution for the minimum-sign probes with exactly four missing singleton blocks. This also excludes all smaller dyadic widths by the same neutral fillers, rather than requiring a sign-subset search at any width.

Use that proof's centered coordinate c(i)=2i−2a−x−z. Enumerate the missing indices {a,a+x,a+z,a+x+z} under 4|xz and 8xz≤b+2z, where b=P/8. There are at most four lone partners, so their signs can be enumerated explicitly. Compare each choice to a baseline with orientation +1 on every full positive pair. The first moment forces exactly r full pairs to flip. Now a full pair with left index 2j contributes, before flipping, the moments
```
Delta2(j) = 16j + 4q+4,
Delta3(j) = 96j² + 48(q+1)j + 6q²+12q+8,
q = −2a−x−z.
```
Therefore the second and third moments force the sum S and squared sum Q of the r flipped pair indices. No enumeration of those subsets is needed: S,Q must be integers, Q≡S mod 2, and
```
S² ≤ r Q,    0 ≤ Q ≤ (b−1)S,    0 ≤ S ≤ r(b−1).
```
The first inequality is Cauchy–Schwarz; the upper bound uses j²≤(b−1)j for each allowed index. At P=1024 no candidate even reaches this upper-bound test. At P=2048, 46 candidates reach it and all fail. The survivors before the upper-bound test all have (x,z,r)=(4,8,6). This is a finite exact obstruction, not a universal sextic bound.

## Replay (Node)

```js
function candidates(P){let b=P/8,L=b*2,rs=[];for(let x=1;x<L;x++)for(let z=x+1;z<L-x;z++)if(x*z%4===0&&8*x*z<=b+2*z)for(let a=0;a<L-x-z;a++){let Z=[a,a+x,a+z,a+x+z],c=i=>2*i-2*a-x-z,goal1=16*x*z,goal3=Z.reduce((s,i,j)=>s+[1,-1,-1,1][j]*c(i)**4,0)+2*x*z,lone=[],full=[];for(let j=0;j<b;j++){let i=2*j,p=Z.includes(i),q=Z.includes(i+1);if(p!==q)lone.push(p?i+1:i);if(!p&&!q)full.push([j,c(i+1)**2-c(i)**2,c(i+1)**3-c(i)**3]);}for(let m=0;m<1<<lone.length;m++){if(m.toString(2).replaceAll("0","").length!==lone.length/2)continue;let R=k=>lone.reduce((s,i,j)=>s+((m>>j&1)?1:-1)*c(i)**k,0),r=(2*full.length+R(1)-goal1)/4;if(r<0||r%1||r>full.length)continue;let T2=(R(2)+full.reduce((s,f)=>s+f[1],0))/2,T3=(R(3)+full.reduce((s,f)=>s+f[2],0)-goal3)/2, q0=-(2*a+x+z),[d2,d3]=[4*q0+4,6*q0*q0+12*q0+8];let S=(T2-d2*r)/16,Q=(T3-d3*r-48*(q0+1)*S)/96;if(S%1||Q%1||Q<S||(Q-S)%2||Q<S*S/r||S<0)continue;rs.push({x,z,a,r,S,Q,lone,m,full:full.map(x=>x[0])});}}return rs}
for(const [P,expected] of [[512,0],[1024,0],[2048,46]]){
 const rows=candidates(P);
 if(rows.length!==expected)throw Error([P,rows.length]);
 if(rows.some(x=>x.S<=x.r*(P/8-1)&&x.Q<=x.S*(P/8-1)))throw Error(P);
}
```

All quantities evaluated here are integers or exact integer ratios with modest numerators; the Cauchy test can equivalently compare Q*r to S*S, with the r=0 case checked through the final upper bounds. Turning this into an all-width proof, or constructing a sextic row beyond this cutoff, remains open in this note. The cutoff only concerns virtual probes in the frozen-sign model.
