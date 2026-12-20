# Exact sweep of the two rotating-cut coincidence seams through level 15

[Shannon's determinant restriction](https://github.com/eliottcassidy2000/math/blob/9485e27e969d7e119da0468e252852e48684a858/research/shannon-collatz-three-rotating-cuts-ordered-slip-coincidence-height.md) reduces simultaneous positive slack in rows 0 and 1 to two types. Using the [original integer cut formula](https://github.com/pml777/collatz-cycle-bound/blob/main/paper/grid_bound.tex), all 84,194 possible inputs through level 15 descend below 2^71 within 474 shortcut steps. This excludes coincidence through that level, not a candidate cycle.

At R=3^ell the determinant-zero interval is x>RD and x≤(R*b_(q−h)−3W)/(6W) in each row. The determinant-one interval is x>(R*b_h−W)/(4W) in each row and x≤2RD−1. They are necessary by comparing the source predecessor cut and its rotated destination cut; the parity multiplier cancels. Thus one may sweep their intersections even without further tight-phase checks.

Exact JS replay:
```js
const rows=[
[217976794617n,137528045312n,1766847064787289313716944447676628225080522413450415828570008717337444372n],
[1411629234715n,890638885193n,1766847064779759393126774879283610802103658955537308274307072049129123079n]
],D=1n<<71n,W=1n<<52n,F=4n*D*W,C=1n<<240n;
function cut(j,p){
  let u=j%8192n,d=j-u,M=C,p0=p;
  while(d){if(d&1n)M=M*p/C;d>>=1n;p=p*p/C}
  let B=0n,b=1n;
  for(let i=0n;i<4n;i++){
    B+=b*(F*M/C);M=M*(p0-C)/C;b=b*(u-i)/(i+1n)
  }
  return B
}
let maxTime=0,total=0;
for(let ell=0;ell<=15;ell++)for(let c=0;c<2;c++){
  let lo=0n,hi=null,R=3n**BigInt(ell);
  for(const[q,h,p]of rows){
    const l=c?(R*cut(h,p)-W)/(4n*W)+1n:R*D+1n;
    const u=c?2n*R*D-1n:(R*cut(q-h,p)-3n*W)/(6n*W);
    if(l>lo)lo=l;if(hi===null||u<hi)hi=u
  }
  let max=0;
  for(let x=lo;x<=hi;x++){
    let y=x,i=0;
    while(y>=D&&i<65536){y=y&1n?(3n*y+1n)/2n:y/2n;i++}
    if(y>=D)throw Error(String(x));
    max=Math.max(i,max);total++
  }
  maxTime=Math.max(maxTime,max);
  console.log(ell,c,String(hi>=lo?hi-lo+1n:0n),max)
}
if(total!==84194||maxTime!==474)throw Error("unexpected census");
```
All levels 0–5 are empty. At level 6 the first seam still has no input and the second has just two. Noncoincident slips and levels beyond 15 are untouched.
