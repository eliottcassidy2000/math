\\ Inverse for the 26,16 contacts in CYCLES.md. No receiver-size cutoff.
inverse(midpoint, sign) = {
  my(norm = midpoint^2 - midpoint*sign + 10, factors = factor(norm));
  my(form = Qfb(24,27,8), count = 0, parity_count = 0);
  for(i=1, matsize(factors)[1], if(!isprime(factors[i,1]), error("unproved prime")));
  print("sign ",sign," factors ", factors);
  fordiv(norm, divisor,
    my(solutions = qfbsolve(form, divisor, 3));
    for(i=1, #solutions,
      forstep(s=-1, 1, 2,
        my(a = s*solutions[i][1], b = s*solutions[i][2]);
        if(a<=0 || b<0, next);
        my(c = (a*midpoint-(14*a+8*b)*sign)/divisor);
        my(d = (sign-(a-b)*c)/a);
        if(denominator(c)!=1 || denominator(d)!=1 || c<=0 || d<0, next);
        if((a-b)*c+a*d!=sign || 38*a*c+21*b*c+14*a*d+8*b*d!=midpoint, error("inverse"));
        count++;
        print([a,b,c,d]);
        if(a%2 && c%2 && b%2==0 && d%2==0, parity_count++);
      )
    )
  );
  print("integral cone ",count," tournament parity ",parity_count);
  [count,parity_count]
};
if(inverse(2^60*(2^61-1),-1)!=[0,0],error("negative target"));
if(inverse(2^60*(2^61-1),1)!=[1,0],error("positive target"));
if(inverse(662824,-1)[2]<1,error("positive control"));
