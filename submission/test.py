"""Independent numerical audit via Born probabilities, explicit matrices and LP."""
import itertools as it
import numpy as np
from scipy.optimize import linprog
import scipy

rng = np.random.default_rng(27261409)
w = np.exp(2j*np.pi/3)
N = np.eye(3, dtype=complex)
X = np.roll(N, 1, axis=0)
Z = np.diag(w**(np.arange(3)**2))
F = w**np.outer(np.arange(3), np.arange(3))/np.sqrt(3)
K = np.zeros((27, 3), complex)
for k, a in it.product(range(3), repeat=2):
    K[9*a + 3*((a-k)%3) + (a+k)%3, k] = 1/np.sqrt(3)
P = K@K.conj().T


def kron(a,b,c):
    return np.kron(a, np.kron(b,c))


def bell():
    # Direct projection on every allowed outcome of each input.
    bases = []
    for exps in ([-5,6,-1], [-5,0,5]):
        U = X.T@np.diag(np.exp(1j*np.pi*np.array(exps)/9))
        ev, v = np.linalg.eig(U)
        basis = v[:,[np.argmin(abs(ev-w**i)) for i in range(3)]]
        assert np.linalg.norm(basis.conj().T@basis - N) < 1e-12
        bases.append(basis)
    B = np.zeros((27,27), complex)
    for settings in it.product(range(2), repeat=3):
        h = sum(settings)
        for outcomes in it.product(range(3), repeat=3):
            if sum(outcomes) % 3 == [0,2,1,0][h]:
                v = kron(*(bases[x][:,j] for x,j in zip(settings,outcomes)))
                B += [1,-1,1,2][h]*np.outer(v,v.conj())
    return B


def audit_bell():
    B = bell()
    L = kron(X,X,X)
    C = kron(Z,Z,Z)
    avg = [a@b for a in (np.eye(27),L,L@L) for b in (np.eye(27),C,C@C)]
    H = sum(g.conj().T@B@g for g in avg)/9
    S = np.diag((np.indices((3,3,3)).sum(0).ravel()%3 == 0).astype(float))
    assert np.linalg.norm((H-np.eye(27))@(np.eye(27)-S)) < 1e-12
    perp = np.eye(27)-P
    assert np.linalg.eigvalsh(perp@(H-np.eye(27)+5*S/3)@perp)[0] > -1e-12
    assert np.linalg.eigvalsh(perp@(H-np.eye(27)+1.65*S)@perp)[0] < -.01
    T = np.diag([13/3,3,3])
    err = np.linalg.norm(H@K - K@T)
    low = np.linalg.eigvalsh(H)[0]
    assert err < 1e-12 and abs(low+2/3)<1e-12
    # Independently test all induced logical rotations by local operations.
    ops = [np.eye(27)] + [kron(*([F@np.linalg.matrix_power(Z,q)]*3)) for q in range(3)]
    assert np.linalg.norm(sum(A.conj().T@S@A for A in ops)-np.eye(27)-3*P)<1e-11
    D = kron(N,X,X.T)
    ensemble = [np.linalg.matrix_power(D,j)@A for A in ops for j in range(3)]
    Y = np.array([K[:,0].conj()@A@K for A in ensemble])
    assert max(np.linalg.norm(A@P-P@A) for A in ensemble) < 1e-12
    tensors = np.array([np.kron(y,y) for y in Y])
    swap = np.eye(9).reshape(3,3,3,3).transpose(1,0,2,3).reshape(9,9)
    assert np.linalg.norm(tensors.conj().T@tensors - np.eye(9)-swap) < 1e-11
    q = np.array([0,1,-1])/np.sqrt(2)
    assert abs(np.max(abs(Y@q)**2)-.5)<1e-12
    print('Born check, K residual %.3g, min averaged eigenvalue %.9g' % (err,low))
    print('Logical second moment verified. Antisymmetric largest overlap squared 0.5.')
    print('Four-sector identity verified. False sector coefficient 1.65 rejected.')
    return ensemble, B, avg


def random_unitary():
    return np.linalg.qr(rng.normal(size=(3,3))+1j*rng.normal(size=(3,3)))[0]


def filters():
    ensemble, B, avg = audit_bell()
    worst = 0.
    for r in range(900):
        q = rng.normal(size=3)+1j*rng.normal(size=3)
        v = K@(q/np.linalg.norm(q))
        U = kron(*(random_unitary() for _ in range(3)))
        f = np.exp(rng.normal(size=(3,3))*10**rng.uniform(-5,1))
        y = kron(*f)*(U@v)
        y /= np.linalg.norm(y)
        d = 0.
        for i in range(3):
            M = np.moveaxis(y.reshape(3,3,3),i,0).reshape(3,9)
            d += abs(np.linalg.eigvalsh(M@M.conj().T)-1/3).sum()/2
        state = U.conj().T@y
        TV = np.sum(abs(abs(y)**2 - abs(U@v)**2))/2
        assert TV <= 6*d+1e-12
        worst = max(worst,TV/d)
        s = np.linalg.norm(P@state)**2
        assert s+1e-12 >= max(0.,1-6*d)**2
        bound = (37*s+7)/12
        values = []
        for j in range(0,12,3):
            choices = [a@state for a in ensemble[j:j+3]]
            y0 = max(choices,key=lambda z: abs(K[:,0].conj()@z))
            for unitary in avg:
                z = unitary@y0
                values.append((z.conj()@B@z).real)
        assert len(values)==36 and sum(values)/36 + 1e-11 >= bound
    print('900 filtered states checked. Largest sample TV / marginal distance %.6g' % worst)


def grids():
    # Independent generation by rows and real feasibility tests.
    rows = list(it.combinations_with_replacement(range(4),3))
    idx = np.indices((3,3,3)).reshape(3,-1)
    A = np.column_stack([np.ones(27)]+[(axis == k) for axis in idx for k in (1,2)])
    ans = [0,0]
    for h in it.product(rows,repeat=3):
        h = np.asarray(h)
        if np.any(np.diff(h,axis=0)<0):
            continue
        sign = np.where(idx[2]>=3-h[idx[0],idx[1]],1,-1)
        result = linprog(np.zeros(7), A_ub=-sign[:,None]*A, b_ub=-np.ones(27),
                         bounds=(None,None), method='highs')
        assert result.status in (0,2)
        ans[result.status//2] += 1
    assert ans==[976,4]
    print('Independent LP feasible / infeasible',ans)


if __name__ == '__main__':
    print('NumPy',np.__version__, 'SciPy', scipy.__version__)
    filters()
    grids()
