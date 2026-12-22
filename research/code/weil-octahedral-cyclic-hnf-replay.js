// Exact column-HNF enumeration of four-coordinate octahedral quotient kernels.
// No dependencies; run with node. Full c<=10 and cyclic c5,8 may take a minute.
function gcd(a,b){while(b)[a,b]=[b,a%b];return Math.abs(a)}
function scan(c,cyclicOnly=false){
  const L=c+1,h=Math.ceil(L/3),lo=Math.ceil(19*L**3/27);
  const hi=cyclicOnly?lo+2*h:L**3-(L-h)**3;
  if(cyclicOnly && L%3!==0) throw new Error("cyclic bracket only certified on critical rungs");
  let searched=0,rows=[];
  for(let n=lo;n<=hi;n++){
    let sols=0,cyc=0,types={},example=null;
    for(let a=L;a<=n;a++){if(n%a)continue;let rem=n/a;
      for(let d=1;d<=rem;d++){if(rem%d)continue;let f=rem/d;
        for(let b=0;b<a;b++){
          let fail=false;
          for(let y=d;y<=c;y+=d){let x0=b*(y/d),x=x0+Math.ceil((-c-x0)/a)*a;if(x<=c-y){fail=true;break}}
          if(fail)continue;
          for(let e=0;e<d;e++)for(let g=0;g<a;g++){
            let g2=[a*d,a*e,b*e-g*d,a*f,b*f,d*f].reduce(gcd);
            if(cyclicOnly&&g2!==1)continue;
            searched++;
            let bad=false;
            for(let z=f;z<=c&&!bad;z+=f){
              let gam=z/f,y0=e*gam;
              for(let y=y0+Math.ceil((-c-y0)/d)*d;y<=c;y+=d){
                let beta=(y-y0)/d,loX=Math.max(-c,-c-y-z),hiX=Math.min(c,c-y-z);
                if(loX>hiX)continue;
                let x0=b*beta+g*gam,x=x0+Math.ceil((loX-x0)/a)*a;
                if(x<=hiX){bad=true;break}
              }
            }
            if(!bad){sols++;let g1=[a,b,g,d,e,f].reduce(gcd),inv=[g1,g2/g1,n/g2].join(",");
              types[inv]=(types[inv]||0)+1;if(g2===1)cyc++;if(!example)example=[a,b,g,d,e,f]
            }
          }
        }
      }
    }
    rows.push({n,sols,cyc,types,example});
    if(sols)return {c,cyclicOnly,searched,rows};
  }
  throw new Error("certified upper bound failed");
}
for(let c=1;c<=10;c++)console.log(JSON.stringify(scan(c)));
for(let c of [5,8])console.log(JSON.stringify(scan(c,true)));
