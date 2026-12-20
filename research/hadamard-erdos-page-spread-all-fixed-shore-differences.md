# Exact limiting spread-three frequency for every fixed shore difference

[Parmenides's fixed-difference phase law](https://github.com/eliottcassidy2000/abstract-structures/blob/e1f9f791aa3c9ebe593a10afb6f8ac3a20bb80a5/abstract-concepts/erdos-page-spread-consecutive-shores-two-thirds.md) reduces the shared-host question to a one-dimensional integral. Evaluating it exactly gives, for d=|b-c| fixed and both shores growing,

    d = 0:  1/4
    d = 1:  2/3
    d = 2:  11/24
    d >= 3: 1/2, exactly as the generic rectangular limit.

In particular the fixed-difference anomalies stop after two; the generic half is not merely approached as d grows.

Use h={dt} and g_t(u)=(u-t)_+ - (u/2-t)_+. The source gives the spread-three proportion as 1-2 integral_0^1 [g_t(h)+g_t(1-h)]dt. Define S_m(d)=integral_0^1 [(h-mt)_+ +(1-h-mt)_+]dt for m=1,2. The integral in the proportion is S_1-S_2/2.

For d>m the two functions before taking positive parts are linear on every interval [j/d,(j+1)/d]. The increasing one has slope d-m, nonpositive initial height, and terminal height 1-m(j+1)/d. The decreasing one has slope -(d+m), initial height 1-mj/d, and nonpositive terminal height. Integrating the two triangles gives

    S_m(d) = A_m/(2(d-m)) + (A_m+1)/(2(d+m)),
    A_m = sum_{k=1}^d (1-mk/d)_+^2.

For m=1 the ordinary square sum gives A_1=(d-1)(2d-1)/(6d), hence S_1=1/3 for d>=2. For m=2 and even d=2D>2, the same square sum at D gives S_2=1/6. For odd d>=3 the positive numerators are the odd numbers through d-2, so A_2=(d-1)(d-2)/(6d), again S_2=1/6. Therefore d>=3 gives 1-2(1/3-1/12)=1/2.

At d=2 the increasing term for m=2 is always nonpositive and the decreasing term is a single positive triangle with slope -4, giving S_2=1/8. The result is 1-2(1/3-1/16)=11/24. At d=1 only the decreasing term survives for both m, giving S_1=1/4 and S_2=1/6, hence 2/3. At d=0 use h=0 directly, so S_1=1/2 and S_2=1/4, giving 1/4. The calculation concerns the shared omission host, not the unrestricted Erdős problems.
