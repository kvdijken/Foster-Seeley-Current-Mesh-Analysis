import marimo

__generated_with = "0.18.4"
app = marimo.App(width="medium", auto_download=["ipynb"])


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Current mesh analysis of a Foster-Seeley detector

    This analysis allows to get expressions to calculate all voltages in the circuit, depending on frequency, component values and coupling coefficient.

    The analysis includes:
    - serial parasitic resistances of the inductors
    - variable damping resistor (load)

    In the model the peak detector part of the circuit has been replaced by a simple arithmetic expression; it is not part of the current mesh.

    The second part of this notebook has the option to change component values and see the changes in circuit response.
    """)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ###This notebook runs on the following:
    Python 3.11.5
    <br>
    <br>
    marimo                        0.18.4
    <br>
    matplotlib                    3.8.0
    <br>
    matplotlib-inline             0.1.6
    <br>
    numpy                         1.26.3
    <br>
    pysmithchart                  0.4.1
    <br>
    scipy                         1.11.4
    <br>
    sympy                         1.12
    <br>
    <br>
    Linux fedora 6.17.12-300.fc43.x86_64 #1 SMP PREEMPT_DYNAMIC Sat Dec 13 05:06:24 UTC 2025 x86_64 GNU/Linux

    Note that later versions of sympy (tested on 1.14) seem to be incapable to solve the matrix equation. I did not get deeper into this.
    """)
    return


@app.cell(hide_code=True)
def _():
    import marimo as mo
    return (mo,)


@app.cell(hide_code=True)
def _():
    import numpy as np
    import sympy as sp
    from sympy.solvers.solveset import linsolve
    from sympy import Matrix, Symbol
    import matplotlib.pyplot as plt
    import scipy
    from pysmithchart import Z_PARAMETER

    plt.rcParams['axes.xmargin'] = 0
    return Matrix, Symbol, Z_PARAMETER, linsolve, np, plt, sp


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Circuit to be analysed
    """)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.image(src="../attachments/Pasted image 20251221143854.png")
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Annotated circuit
    """)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.image(src="../attachments/Pasted image 20251221144713.png")
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Symbol definitions
    """)
    return


@app.cell
def _(sp):
    # mesh currents
    Ib, Ic, Id, Ie, If = sp.symbols('I_B I_C I_D I_E I_F') 
    I1 = sp.symbols('I_1')

    # component values
    Rc = sp.symbols('R_c')
    R3 = sp.symbols('R_3')
    Rp, Rs = sp.symbols('R_p R_s')
    Lp, Ls = sp.symbols('L_P L_S')
    Cc, C2 = sp.symbols('C_C C_2')
    RL1, RL2 = sp.symbols('R_L1 R_L2')

    # frequency
    W = sp.symbols('w')

    # coupling constant
    K = sp.symbols('k')
    return (
        C2,
        Cc,
        I1,
        Ib,
        Ic,
        Id,
        Ie,
        If,
        K,
        Lp,
        Ls,
        R3,
        RL1,
        RL2,
        Rc,
        Rp,
        Rs,
        W,
    )


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Impedances and mutual inductances
    """)
    return


@app.cell
def _(C2, Cc, K, Lp, Ls, Rs, W, sp):
    S = sp.I * W # done this way to make it explicit complex

    # Calculate top and lower secondary inductance
    Ls1 = Ls / 4
    Ls2 = Ls / 4
    Rs1 = Rs / 2
    Rs2 = Rs / 2

    # impedances
    ZCc = 1/(S*Cc)
    ZC2 = 1/(S*C2)

    # Mutual inductances
    Mp1 = K * sp.sqrt(Lp*Ls1)
    Mp2 = K * sp.sqrt(Lp*Ls2)
    M12 = Ls / 4
    return Ls1, Ls2, M12, Mp1, Mp2, Rs1, Rs2, S, ZC2, ZCc


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Current mesh equations
    """)
    return


@app.cell
def _(
    I1,
    Ib,
    Ic,
    Id,
    Ie,
    If,
    Lp,
    Ls1,
    Ls2,
    M12,
    Mp1,
    Mp2,
    R3,
    RL1,
    RL2,
    Rc,
    Rp,
    Rs1,
    Rs2,
    S,
    ZC2,
    ZCc,
    sp,
):

    # Express component currents in terms of mesh currents 
    Ia = I1
    Ip = Ia - Ie
    ICc = Ie
    IRc = If
    Is1 = If - Ib
    Is2 = Ie - Ib
    IC2 = Ib - Ic
    IRL1 = Id - If
    IRL2 = Ie - Id
    IR3 = Ic - Id

    # Express component voltages in terms of mesh currents
    VLp = S * (Lp*Ip + Mp1*Is1 + Mp2*Is2) 
    VRp = Ip * Rp
    VCc = ICc * ZCc
    VRc = IRc * Rc
    VLs1 = S * (Mp1*Ip + Ls1*Is1 + M12*Is2)
    VRs1 = Is1 * Rs1
    VLs2 = S * (Mp2*Ip + M12*Is1 + Ls2*Is2)
    VRs2 = Is2 * Rs2
    VC2 = IC2 * ZC2
    VRL1 = IRL1 * RL1
    VRL2 = IRL2 * RL2
    VR3 = IR3 * R3

    # Put voltages into KVL for the mesh currents
    # EqA not required
    EqB = sp.Eq(VC2-VRs2-VLs2-VLs1-VRs1,0) # mesh B
    EqC = sp.Eq(-VC2+VR3,0) # mesh C
    EqD = sp.Eq(VRL1-VRL2-VR3,0) # mesh D
    EqE = sp.Eq(-VLp-VRp+VCc+VLs2+VRs2+VRL2,0) # mesh E
    EqF = sp.Eq(VRc-VRL1+VRs1+VLs1,0) # mesh F
    return EqB, EqC, EqD, EqE, EqF


@app.cell(hide_code=True)
def _(EqB, EqC, EqD, EqE, EqF):
    Sys_ = [EqB,EqC,EqD,EqE,EqF]
    Sys_
    return (Sys_,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Put the mesh equations into matrix form
    We work towards a form of **A∙x = B**, where **A** is a coefficient matrix, **x = [I<sub>b</sub>, I<sub>c</sub>, I<sub>d</sub>, I<sub>e</sub>, I<sub>f</sub>]** is a vector of unknowns to be solved, and **B** is a constant vector.
    """)
    return


@app.cell
def _(Ib, Ic, Id, Ie, If, Sys_, sp):
    # A.X = B
    X = [Ib,Ic,Id,Ie,If]
    A, B = sp.linear_eq_to_matrix(Sys_,X)
    return A, B, X


@app.cell(hide_code=True)
def _(A):
    # coefficient matrix
    print("coefficient matrix A")
    A
    return


@app.cell(hide_code=True)
def _(Matrix, X):
    # vector of unknowns
    print("vector of unknowns")
    Matrix(X)
    return


@app.cell(hide_code=True)
def _(B):
    # constants vector
    print("constants vector B")
    B
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Function definitions to hide coefficients with placeholders
    """)
    return


@app.cell(hide_code=True)
def _(Matrix, Symbol, sp):
    # hide functions

    hide = {}

    # replace all matrix contents with free symbols with a coefficient
    # placeholder and remember placeholders and original matrix contents
    # pairwise.
    # Returns a new matrix object
    def hide_expressions(M: Matrix):
        R = M.copy()
        _rows, _cols = R.shape
        _n = len(hide)
        for _r in range(_rows):
            for _c in range(_cols):
                _cell = R[_r,_c]
                if len(_cell.free_symbols) > 0:
                    # check if we encountered this expression before
                    # put the replacement we used that previous time 
                    # in _replacement
                    _replacement = None
                    for _item in hide.items():
                        _key = _item[0] # replacement for original coefficient
                        _value = _item[1] # an original coefficient
                        _Factor = _cell / _value
                        if len(_Factor.free_symbols) == 0:
                            # only a constant factor different
                            _replacement = _key * _Factor
                            break

                    if _replacement is None:
                        # create a new coefficient replacement
                        _n = _n + 1
                        _replacement = sp.symbols(f'H_{int(_n)}')
                        # put true coefficient in the hide
                        hide[_replacement] = _cell
                    else:
                        # we encountered this expression before
                        pass

                    # replace cell content with this placeholder
                    R[_r,_c] = _replacement
        return R

    # replace all placeholders in the expression with
    # their original expressions
    # Returns a new matrix object
    def unhide_expressions(S: Symbol, simplify=False):
        R = S.copy()
        # S.free_symbols must ONLY be replacement symbols!
        for f in R.free_symbols:
            R = R.subs(f,hide[f])
        if simplify:
            R = R.simplify()
        return R
    return hide, hide_expressions, unhide_expressions


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Replace complex coefficients with placeholders
    """)
    return


@app.cell(hide_code=True)
def _(A, hide, hide_expressions):
    # coefficient matrix A
    hide.clear()
    A_ = hide_expressions(A)
    print("coefficient matrix A")
    A_
    return (A_,)


@app.cell(hide_code=True)
def _(B, hide_expressions):
    # constants vector B
    B_ = hide_expressions(B)
    print("constants vector B")
    B_
    return (B_,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Solve the system **A ∙ x = B**
    """)
    return


@app.cell
def _(A_, B_, linsolve):
    Sol_ = linsolve((A_,B_))
    Sol_ = list(Sol_)[0]
    return (Sol_,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Extract the mesh currents from the solution
    """)
    return


@app.cell
def _(Sol_, X, unhide_expressions):
    def Sol(C):
        S = Sol_[X.index(C)]
        S = unhide_expressions(S)
        return S
    return (Sol,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Calculate output voltage V<sub>out</sub> from the mesh currents and KVL
    """)
    return


@app.cell
def _(Id, Ie, If, RL1, RL2, Sol, sp):
    Vb = (Sol(Id) - Sol(If)) * RL1
    Vd = (Sol(Ie) - Sol(Id)) * RL2
    Vout = sp.Abs(Vb) - sp.Abs(Vd)
    Vout
    return Vb, Vd, Vout


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Lambdify the V<sub>out</sub> solution to a python function
    """)
    return


@app.cell
def _(Vout):
    Vout.free_symbols
    return


@app.cell
def _(C2, Cc, I1, K, Lp, Ls, R3, RL1, RL2, Rc, Rp, Rs, Vb, Vd, Vout, W, sp):
    vb_f = sp.lambdify([Lp,Ls,K,Cc,C2,RL1,RL2,Rc,W,I1,Rp,Rs,R3],Vb,modules=["numpy"])
    vd_f = sp.lambdify([Lp,Ls,K,Cc,C2,RL1,RL2,Rc,W,I1,Rp,Rs,R3],Vd,modules=["numpy"])
    vout_f = sp.lambdify([Lp,Ls,K,Cc,C2,RL1,RL2,Rc,W,I1,Rp,Rs,R3],Vout,modules=["numpy"])
    vout_f
    return vb_f, vd_f, vout_f


@app.cell(hide_code=True)
def _(sliders):
    fc = sliders[0].value*1e6
    bw = sliders[1].value*1e6
    i1 = sliders[2].value * 1e-3
    rc = sliders[3].value * 1e3
    lp = sliders[4].value * 1e-6
    ls = sliders[5].value * 1e-6
    k = sliders[6].value
    cc = sliders[7].value * 1e-12
    c2 = sliders[8].value * 1e-12
    rl1 = 100000
    rl2 = rl1
    rp = sliders[9].value
    rs = sliders[10].value
    r3 = sliders[11].value * 1000

    print(f'cc = {int(cc*1e12)}pF')
    print(f'c2 = {int(c2*1e12)}pF')
    print(f'lp = {int(lp*1e6)}uH')
    print(f'ls = {int(ls*1e6)}uH')
    print(f'rl1 = {rl1/1000} kΩ')
    print(f'rl2 = {rl2/1000} kΩ')
    print(f'rc = {rc/1000} kΩ')
    print(f'rp = {rp} Ω')
    print(f'rs = {rs} Ω')
    print(f'r3 = {r3} Ω')
    print(f'k = {k}')
    return bw, c2, cc, fc, i1, k, lp, ls, r3, rc, rl1, rl2, rp, rs


@app.cell(hide_code=True)
def _(mo):
    sliders = mo.ui.array([
        mo.ui.slider(label=r'$f_c$ (MHz)',start=0,stop=20,step=0.1,value=10.7),
        mo.ui.slider(label=r'$bw$ (MHz)',start=.1,stop=20,step=0.1,value=1),
        mo.ui.slider(label=r'$i_1$ (mA)',start=0,stop=100,step=1,value=10),
        mo.ui.slider(label=r'$R_c$ (kΩ)',start=0,stop=100,step=1,value=10),
        mo.ui.slider(label=r'$L_p$ (µH)',start=1,stop=10,step=.1,value=1),
        mo.ui.slider(label=r'$L_s$ (µH)',start=1,stop=10,step=.1,value=5),
        mo.ui.slider(label=r'$k$',start=0,stop=1,step=0.025,value=0.1),
        mo.ui.slider(label=r'$C_c$ (pF)',start=1,stop=100,step=1,value=1),
        mo.ui.slider(label=r'$C_2$ (pF)',start=1,stop=1000,step=.1,value=44),

        mo.ui.slider(label=r'$R_p$ (Ω)',start=0,stop=10,step=0.1,value=1),
        mo.ui.slider(label=r'$R_s$ (Ω)',start=0,stop=10,step=0.1,value=1),
        mo.ui.slider(label=r'$R_3$ (kΩ)',start=0,stop=1000,step=1,value=500),
    ])
    #sliders
    return (sliders,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Component values
    """)
    return


@app.cell(hide_code=True)
def _(mo, sliders):
    slider_rows = [
        mo.hstack([s, mo.md(f"**{s.value}**")], justify='start') for s in sliders
    ]

    # --- Step 3: Display the rows vertically ---
    # `mo.vstack` takes our list of rows and stacks them vertically.
    mo.vstack(slider_rows)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Plot
    """)
    return


@app.cell(hide_code=True)
def _(f_, fc, plt, vout_):
    plt.plot(f_/1e6,vout_,'k',label='Vout')
    plt.xlabel('f (MHz)')
    plt.ylabel(r'$|V_{out}|$ (V)')
    plt.axvline(fc/1e6,c='k',lw=.75,ls='-.')
    plt.title('s-curve')
    plt.grid()
    plt.legend()
    plt.gca()
    return


@app.cell(hide_code=True)
def _(
    bw,
    c2,
    cc,
    fc,
    i1,
    k,
    lp,
    ls,
    np,
    plt,
    r3,
    rc,
    rl1,
    rl2,
    rp,
    rs,
    vb_f,
    vd_f,
    vout_f,
):
    f_ = np.linspace(fc-bw/2,fc+bw/2,10000)
    w_ = 2*np.pi*f_

    vout_ = vout_f(lp,ls,k,cc,c2,rl1,rl2,rc,w_,i1,rp,rs,r3)
    vb_ =     vb_f(lp,ls,k,cc,c2,rl1,rl2,rc,w_,i1,rp,rs,r3)
    vd_ =     vd_f(lp,ls,k,cc,c2,rl1,rl2,rc,w_,i1,rp,rs,r3)

    vb_magn = np.abs(vb_)
    vd_magn = np.abs(vd_)

    #plt.plot(f_/1e6,vout_,'k',label='Vout')
    plt.plot(f_/1e6,vb_magn,label='|Vb|',c='C0')
    plt.plot(f_/1e6,vd_magn,label='|Vd|',c='C1')
    plt.xlabel('f (MHz)')
    plt.axvline(fc/1e6,c='k',lw=.75,ls='-.')
    plt.ylabel(r'$|V_b|$, $|V_d|$ (V)')
    plt.title(r'$|V_b|$ and $|V_d|$ vs. frequency')
    plt.grid()
    plt.legend()
    plt.gca()
    return f_, vb_, vd_, vout_, w_


@app.cell(hide_code=True)
def _(f_, np, plt, vb_, vd_):
    vb_angle = np.unwrap(np.angle(vb_))
    vd_angle = np.unwrap(np.angle(vd_))

    diff = np.unwrap(vd_angle-vb_angle)

    vb_angle *= 180/np.pi
    vd_angle *= 180/np.pi
    diff *= 180/np.pi

    plt.plot(f_/1e6,vb_angle,label='Vb',c='C0')
    plt.plot(f_/1e6,vd_angle,label='Vd',c='C1')
    plt.plot(f_/1e6,diff,label='diff',c='k')
    plt.xlabel('f (MHz)')
    plt.ylabel(r'phase ($\degree$)')
    plt.title(r'$V_b$ and $V_d$ phase, and their difference vs. frequency')
    plt.grid()
    plt.legend()
    plt.gca()
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ### Input impedance
    """)
    return


@app.cell(hide_code=True)
def _(I1, Ib, Ie, If, Lp, Mp1, Mp2, Rp, S, Sol):
    SolIe = Sol(Ie)
    SolIs1 = Sol(If) - Sol(Ib)
    SolIs2 = Sol(Ie) - Sol(Ib)
    SolIp = I1 - Sol(Ie)
    Vp = (I1 - Sol(Ie)) * Rp + S * (Lp*SolIp + Mp1*SolIs1 + Mp2*SolIs2) 
    Zin = Vp / SolIp
    return Vp, Zin


@app.cell
def _(Vp):
    Vp.free_symbols
    return


@app.cell(hide_code=True)
def _(C2, Cc, I1, K, Lp, Ls, R3, RL1, RL2, Rc, Rp, Rs, W, Zin, sp):
    zin_f = sp.lambdify([Lp,Ls,K,Cc,C2,RL1,RL2,Rc,W,I1,Rp,Rs,R3],Zin,modules=["numpy"])
    zin_f
    return (zin_f,)


@app.cell(hide_code=True)
def _(
    Z_PARAMETER,
    c2,
    cc,
    fc,
    i1,
    k,
    lp,
    ls,
    np,
    plt,
    r3,
    rc,
    rl1,
    rl2,
    rp,
    rs,
    w_,
    zin_f,
):
    zin = zin_f(lp,ls,k,cc,c2,rl1,rl2,rc,w_,i1,rp,rs,r3)
    _wc = 2*np.pi*fc
    zin_fc = zin_f(lp,ls,k,cc,c2,rl1,rl2,rc,_wc,i1,rp,rs,r3)
    plt.figure(figsize=(8,8))
    params = {
        "grid_major_color_x": "k",
        "grid_major_color_y": "k",
        "grid_minor_enable": True,
        "axes.normalize": False,
        "axes.normalize.label": False
    #    "grid_minor_color_x": "blue",
    #    "grid_minor_color_y": "blue",
    }
    plt.subplot(1, 1, 1, projection="smith",**params)
    plt.plot(zin,'C0',datatype=Z_PARAMETER, marker="",lw=3,label=r'$Z_{in}$')
    plt.plot(zin_fc,'C1',datatype=Z_PARAMETER, markersize=8,label=r'$Z_{in,f=f_c}$')
    plt.title(r'$Z_{in}$ vs. frequency')
    plt.legend()
    plt.gca()
    return (params,)


@app.cell(hide_code=True)
def _(
    Z_PARAMETER,
    cc,
    fc,
    i1,
    k,
    lp,
    ls,
    np,
    params,
    plt,
    r3,
    rc,
    rl1,
    rl2,
    rp,
    rs,
    zin_f,
):
    # Input impedance vs. C2
    _c2 = np.linspace(40,50,500) # in pF
    _w = 2*np.pi*fc
    _zin_c2 = zin_f(lp,ls,k,cc,_c2*1e-12,rl1,rl2,rc,_w,i1,rp,rs,r3)

    if False:
        plt.figure(figsize=(8,8))
        plt.subplot(1, 1, 1, projection="smith",**params)
        plt.plot(_zin_c2,'C0',datatype=Z_PARAMETER, marker="",lw=3,label=r'$Z_{in}$')
    else:
        plt.plot(_c2,np.abs(_zin_c2),'k',label=r'$|Z_{in|}$')
        plt.plot(_c2,np.imag(_zin_c2),'k--',label=r'im($Z_{in}$)')
        plt.grid()
        plt.xlabel(r'$C_2$ (pF)')
        plt.ylabel(r'$Z_{in}$ (Ω)')
    plt.title(r'$Z_{in}$ vs. $C_2$')
    plt.legend()
    plt.gca()
    return


@app.cell(hide_code=True)
def _(bw, c2, cc, fc, i1, k, lp, ls, np, plt, r3, rc, rl1, rl2, rp, rs, zin_f):
    # Input impedance vs. f
    _f = np.linspace(fc-bw/2,fc+bw/2,500)
    _w = 2*np.pi*_f
    _zin = zin_f(lp,ls,k,cc,c2,rl1,rl2,rc,_w,i1,rp,rs,r3)

    fig,ax1 = plt.subplots()

    ax1.plot(_f/1e6,np.abs(_zin),'k',label=r'$|Z_{in}|$')
    ax1.grid()
    ax1.set_xlabel(r'$f$ (MHz)')
    ax1.set_ylabel(r'$Z_{in}$ (Ω)')
    ax1.plot(_f/1e6,np.imag(_zin),'k--',label=r'im($Z_{in}$)')

    plt.title(r'$Z_{in}$ vs. frequency')
    plt.legend()
    plt.gca()
    return


if __name__ == "__main__":
    app.run()
