"use strict";
// Exact five-cut distribution check for integral weights.
let tested=0, equal=0, maxRatio=0;
for(let N=1;N<=45;N++)
  for(let a=0;a<=N;a++)
    for(let b=0;b<=N-a;b++)
      for(let c=0;c<=N-a-b;c++)
        for(let d=0;d<=N-a-b-c;d++){
          const e=N-a-b-c-d, p=[a*b,b*c,c*d,d*e,e*a];
          const score=10*p.reduce((s,x)=>s+x,0)+25*Math.min(...p);
          if(score>3*N*N) throw Error([a,b,c,d,e].join(","));
          if(score===3*N*N){
            if(a!==b || b!==c || c!==d || d!==e) throw Error("unequal tie");
            equal++;
          }
          tested++; maxRatio=Math.max(maxRatio,score/(3*N*N));
        }
console.log({tested,equal,maxRatio});

