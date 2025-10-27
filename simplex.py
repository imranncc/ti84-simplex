# spx_rev.py — Revised Simplex (Phase I/II) for TI-84 CE Python, RAM-tight
# Input:
# n m
# c1 ... cn
# (repeat m) a1 ... an  s  b     with s: -1 <=, 0 =, 1 >=
import gc
EPS=1e-9

def gj_inv(M):  # Gauss-Jordan inverse, in-place-ish; returns inverse or None if singular
    n=len(M)
    # build augmented [M | I]
    A=[M[i][:] + [0.0]*n for i in range(n)]
    for i in range(n): A[i][n+i]=1.0
    # elimination
    for col in range(n):
        # find pivot
        piv=col; pv=abs(A[piv][col])
        if pv<EPS:
            # try to find a better pivot below
            for r in range(col+1,n):
                v=abs(A[r][col])
                if v>pv: piv=r; pv=v
        if pv<EPS: return None
        if piv!=col:
            A[col],A[piv]=A[piv],A[col]
        # scale row
        inv=1.0/A[col][col]
        row=A[col]
        for j in range(2*n): row[j]*=inv
        # eliminate others
        for r in range(n):
            if r==col: continue
            factor=A[r][col]
            if abs(factor)<=EPS: continue
            rr=A[r]
            for j in range(2*n): rr[j]-=factor*row[j]
    # extract right half
    return [row[n:] for row in A]

def dot(u,v):
    s=0.0
    for i in range(len(u)): s+=u[i]*v[i]
    return s

def matvec(M,v):
    return [dot(row,v) for row in M]

def col(A,j):
    return [A[i][j] for i in range(len(A))]

def add_slack_surplus(n,m,A,S,B):  # returns Aext (m x (n+sl)), sl_count
    sl=0
    # count slacks/surpluses
    for i in range(m):
        if S[i]!=0: sl+=1
    # build extended A with slacks/surpluses only (no artificials stored)
    Aext=[A[i][:] + [0.0]*sl for i in range(m)]
    sidx=0
    for i in range(m):
        if S[i]==-1:           # <= : +si
            Aext[i][n+sidx]=1.0; sidx+=1
        elif S[i]==1:          # >= : -si  (+ artificial basic but not stored)
            Aext[i][n+sidx]=-1.0; sidx+=1
        else:                  # = : no slack
            pass
    return Aext, sl

def read_instance():
    nm=input().split()
    n=int(nm[0]); m=int(nm[1])
    c=[float(x) for x in input().split()]
    A=[]; S=[]; B=[]
    for _ in range(m):
        parts=input().split()
        parts=[float(x) for x in parts]
        s=int(parts[-2]); b=parts[-1]
        a=parts[:-2]
        A.append(a); S.append(s); B.append(b)
    # normalize RHS >= 0
    for i in range(m):
        if B[i] < -EPS:
            B[i] = -B[i]
            for j in range(n): A[i][j] = -A[i][j]
            if S[i]==-1: S[i]=1
            elif S[i]==1: S[i]=-1
            else: S[i]=0
    return n,m,c,A,S,B

def revised_simplex():
    n,m,c,A,S,b = read_instance()
    gc.collect()
    # Build A with slacks/surpluses; track which rows need artificials
    Aext, sl = add_slack_surplus(n,m,A,S,b)
    Ntot = n + sl  # number of stored columns
    # Basis bookkeeping: for each row i store (kind, idx)
    # kind: 0=orig var, 1=slack/surplus, 2=artificial (unit column e_i)
    # idx:  column index for kind 0/1  (0..n-1 or n..n+sl-1); idx unused for artificial
    basic_kind=[0]*m
    basic_idx=[0]*m
    # initial basis: <= rows use slack (kind=1), others use artificial (kind=2)
    sscan=0
    for i in range(m):
        if S[i]==-1:  # <=
            basic_kind[i]=1; basic_idx[i]=n+sscan; sscan+=1
        elif S[i]==1: # >=
            basic_kind[i]=2; basic_idx[i]= -1
            sscan+=1  # we did add a surplus column at this row position
        else:         # =
            basic_kind[i]=2; basic_idx[i]= -1
    # Phase I: minimize sum of artificials => maximize -sum(artificials)
    # We only store non-artificial columns (orig+slacks). To compute reduced costs:
    # y^T = c_B^T B^{-1}, where c_B has 1 for artificial basics else 0.
    # Build B from basic columns each iteration and invert.
    def build_B():
        # B is m x m; column k is:
        #  - col from Aext for kind 0/1 basic at row k
        #  - unit vector e_k for artificial at row k
        Bmat = [[0.0]*m for _ in range(m)]
        for r in range(m):
            k=basic_kind[r]
            if k==2:  # artificial -> e_r
                Bmat[r][r]=1.0
            else:
                j=basic_idx[r]
                # copy column j of Aext into column r of B
                for i in range(m): Bmat[i][r]=Aext[i][j]
        return Bmat

    # helper: compute entering column direction d = B^{-1} * a_j
    # and reduced cost r_j = c_j - y^T a_j. In Phase I, c_j=0 for stored columns.
    # y^T = c_B^T B^{-1} with c_B[i]=1 if row i has artificial basic else 0.
    def phase1():
        while True:
            Bmat=build_B()
            Binv=gj_inv(Bmat)
            if Binv is None:
                print("INF"); return 2
            # y^T = c_B^T Binv  (c_B = 1 on artificial rows)
            # We can compute r_j = - y^T a_j because c_j=0 for non-artificials
            y=[0.0]*m
            for i in range(m):
                if basic_kind[i]==2:  # artificial
                    # add row i of Binv to y (since c_B has 1 at i)
                    Ri=Binv[i]
                    for k in range(m): y[k]+=Ri[k]
            # find entering with largest positive reduced cost
            enter=-1; best=0.0
            for j in range(Ntot):
                # a_j = column j of Aext
                aj=[Aext[i][j] for i in range(m)]
                # r_j = - y^T a_j
                # compute t = y^T a_j
                t=0.0
                for k in range(m): t+= y[k]*aj[k]
                rj = -t
                if rj>best+EPS:
                    best=rj; enter=j
            if enter==-1:
                # optimal for Phase I: check feasibility (sum artificials == 0)
                # value = c_B^T x_B ; with initial rhs b, and basics as B^{-1} b
                xb = matvec(Binv, b)
                val=0.0
                for i in range(m):
                    if basic_kind[i]==2: val+=xb[i]
                if abs(val)>1e-7:
                    print("INF"); return 2
                # drop any artificial still basic by trying to pivot in any feasible non-artificial
                # simple sweep to eliminate artificials if possible
                for i in range(m):
                    if basic_kind[i]==2:
                        # try to bring in a non-artificial with nonzero a_ij
                        # prefer a slack/surplus/variable with nonzero coefficient in row i
                        cand=-1
                        for j in range(Ntot):
                            if abs(Aext[i][j])>EPS:
                                cand=j; break
                        if cand!=-1:
                            # d = Binv * a_cand
                            aj=[Aext[k][cand] for k in range(m)]
                            d = matvec(Binv, aj)
                            if abs(d[i])>EPS:
                                # pivot leaving i, entering cand: update basis only
                                basic_kind[i] = 0 if cand<n else 1
                                basic_idx[i]  = cand
                return 0
            # direction d = Binv * a_enter
            aj=[Aext[i][enter] for i in range(m)]
            d=matvec(Binv, aj)
            # ratio test: choose leaving row among d_i>0
            tmin=None; leave=-1
            for i in range(m):
                if d[i]>EPS:
                    # xb = Binv*b
                    # To save RAM, compute on the fly:
                    # xi = (row i of Binv) dot b
                    xi=0.0
                    Ri=Binv[i]
                    for k in range(m): xi+=Ri[k]*b[k]
                    t=xi/d[i]
                    if (tmin is None) or (t<tmin-EPS) or (abs(t-tmin)<=EPS and i<leave):
                        tmin=t; leave=i
            if leave==-1:
                print("UNBD"); return 1
            # pivot: update basis only (actual numbers updated next loop when Binv recomputed)
            basic_kind[leave] = 0 if enter < n else 1
            basic_idx[leave]  = enter

    st=phase1()
    if st!=0: return
    gc.collect()

    # Phase II: original objective (maximize c^T x); reduced costs r_j = c_j - y^T a_j, with y^T = c_B^T Binv
    # c_B depends on which stored col (orig/slack) is basic; slack costs are 0.
    def phase2():
        while True:
            Bmat=build_B()
            Binv=gj_inv(Bmat)
            if Binv is None:
                print("INF"); return 2
            # c_B
            cB=[0.0]*m
            for i in range(m):
                if basic_kind[i]==0:  # original var
                    cB[i]= c[basic_idx[i]]
                else:
                    cB[i]= 0.0  # slack/surplus or artificial (should be none now)
            # y^T
            y=[0.0]*m
            # y^T = c_B^T Binv : compute y = Binv^T c_B
            # But we can do y^T = c_B^T Binv by summing cB[i]*Binv[i][k]
            for i in range(m):
                if abs(cB[i])>EPS:
                    Ri=Binv[i]
                    for k in range(m): y[k]+= cB[i]*Ri[k]
            # choose entering: max positive reduced cost
            enter=-1; best=0.0
            for j in range(Ntot):
                # c_j
                cj = c[j] if j<n else 0.0
                # r_j = c_j - y^T a_j
                t=0.0
                for k in range(m): t+= y[k]*Aext[k][j]
                rj = cj - t
                if rj>best+EPS:
                    best=rj; enter=j
            if enter==-1:
                # optimal: compute x_B and report x, z
                xb = matvec(Binv, b)
                x=[0.0]*n
                for i in range(m):
                    if basic_kind[i]==0:
                        x[basic_idx[i]] = xb[i]
                z=0.0
                for j in range(n): z+= c[j]*x[j]
                for j,val in enumerate(x,1): print("x{}={:.10g}".format(j,val))
                print("z*={:.10g}".format(z))
                return 0
            # direction
            aj=[Aext[i][enter] for i in range(m)]
            d=matvec(Binv, aj)
            # ratio test
            tmin=None; leave=-1
            # precompute xb once
            xb=matvec(Binv, b)
            for i in range(m):
                if d[i]>EPS:
                    t=xb[i]/d[i]
                    if (tmin is None) or (t<tmin-EPS) or (abs(t-tmin)<=EPS and i<leave):
                        tmin=t; leave=i
            if leave==-1:
                print("UNBD"); return 1
            basic_kind[leave] = 0 if enter < n else 1
            basic_idx[leave]  = enter

    phase2()

revised_simplex()
