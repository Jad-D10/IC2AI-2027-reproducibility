# Inherited methods used by the two sensitivity studies

The [objective design](rq1/DESIGN.md) and [stability design](rq2/DESIGN.md) specify the actual comparisons. This note records the parts of the earlier calibration and stability protocols required to interpret them. The earlier calibration pilot's separate search arms and the broader stability audit do not enter either replay.

## Scaling the tracking loss

The two scores summarize four integrated axis errors. Je averages each error divided by its corresponding scale (0.41, 0.023, 0.026, 0.021). Jt first converts to RMS by dividing by the square root of 12 s and uses (0.10, 0.02, 0.02, 0.03). Different relative weights across the axes can therefore change which gains win.

Campaign 9 fixed one scale for all fitted laws. The [calibration](calibration.py) uses short-stage Campaign 8 validation data for ABS-S, ABS-M, SMC-S and SMC-M. It checks Je, V and X against the historical lock, rebuilds both tracking scores from all 3,840 axis rows and checks the recorded delay order. Average over 16 conditions per endpoint, take the median over distinct physical gain vectors in each split and law, then average the 80 cell medians. All three historical K variants inherit the same constants. Test outcomes play no role in this normalization.

Write the respective development references as $a_e$, $a_t$ and $b$ for Je, Jt and V. For either score $J_q$, the common dimensionless objective is

$$
J_q/a_q + \lambda V/b, \qquad \lambda=b/(5000a_e)=0.44186101360587265 .
$$

Multiplying by $a_e$ restores the inherited units. The completed-case score thus changes from Je + V/5000 to 2.1551004771975526 Jt + V/5000. Both use the original search clipping and stop penalties. The denominator reflects an inherited choice of activity weight. It has no established interpretation as a physical actuator limit. Matching the scale at the reference does not equate local trade-offs. The [validation rules](rq1/DESIGN.md) remain separate from the training penalty.

## Checking nominal sampled hover

The [floating-point map](rq2/screen.py) and [integer Schur test](rq2/schur.py) represent the same transverse linearization at level hover with a settled reference, nominal parameters and an interior inverse. At this point P, L and R have the same derivative. Two motor directions produce no wrench, and each decays by the RK4 multiplier 217161/240000 per tick. Extra delay memory on these directions adds zero eigenvalues. The remaining map uses four delivered wrench channels, controller states and the 0- or 4-tick queue. ABS retains mass adaptation and omits neutral estimate directions. This reduction depends on identical lag and fixed nominal geometry.

With desired-minus-actual error $e$, error rate $v$, delivered wrench perturbation $w$ and held command $u$, each channel satisfies

$$
\dot e=v,\quad H_i\dot v=-D_i v-w,\quad \dot w=50(u-w),\quad \dot u=0.
$$

The masses and inertias are (2.1, 0.031, 0.034, 0.064) in SI units and damping coefficients are (0.15, 0.12, 0.12, 0.12). The archived hold uses a step of 1/500 s. One implementation computes eigenvalues of the reduced discrete map. The independent calculation uses the four RK4 slopes on basis columns with rational constants and the exact stored binary64 gains. Clearing denominators without pole cancellation gives degree $16+4d$ for PID and LQI, $13+4d$ for ABS and $12+4d$ for SMC at $d$ ticks of delay. The dense LQI case uses a four-column determinant.

For a polynomial $p$ of degree $n$ with leading and constant coefficients $l,t$, the sign check rejects when $|t|>|l|$. For $|t|<|l|$ the next polynomial is

$$
q(z)=(l p(z)-t z^n p(1/z))/z .
$$

This Schur recursion preserves the count of exterior roots under a strict reduction. Reaching a constant through strict reductions certifies a pass. A tied pivot halts verification. These checks apply to the real-arithmetic local model with fixed gains. They cannot establish nonlinear performance, an attraction radius or safety at untested delays.
