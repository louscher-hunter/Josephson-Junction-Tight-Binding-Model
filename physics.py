# regular semiconducting wire

def H0(n, t=1, E_s1=0):
    E_s1 = 0
    t = 1

    H = np.zeros((n,n),dtype = complex)

    for i in range(n):
        H[i,i] = E_s1
        if i < n-1:
            H[i,i+1] = -t
            H[i+1,i] = -t

    return H

# supercon