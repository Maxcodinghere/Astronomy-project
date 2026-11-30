import numpy as np

G = 4 * np.pi ** 2

def accel(pos, m):
    d = pos[None, :, :] - pos[:, None, :]
    r3 = (np.sum(d ** 2, axis=2) + np.eye(len(m))) ** 1.5
    return G * np.sum(m[None, :, None] * d / r3[:, :, None], axis=1)

def energy(pos, vel, m):
    ke = 0.5 * np.sum(m * np.sum(vel ** 2, axis=1))
    d = pos[:, None, :] - pos[None, :, :]
    r = np.sqrt(np.sum(d ** 2, axis=2))
    i, j = np.triu_indices(len(m), 1)
    pe = -G * np.sum(m[i] * m[j] / r[i, j])
    return ke + pe

def angular_momentum(pos, vel, m):
    return np.linalg.norm(np.sum(m[:, None] * np.cross(pos, vel), axis=0))

def euler(pos, vel, m, dt):
    a = accel(pos, m)
    return pos + vel * dt, vel + a * dt

def leapfrog(pos, vel, m, dt):
    a = accel(pos, m)
    vh = vel + 0.5 * dt * a
    pos = pos + dt * vh
    vel = vh + 0.5 * dt * accel(pos, m)
    return pos, vel

def rk4(pos, vel, m, dt):
    k1v = accel(pos, m);                  k1x = vel
    k2v = accel(pos + 0.5 * dt * k1x, m); k2x = vel + 0.5 * dt * k1v
    k3v = accel(pos + 0.5 * dt * k2x, m); k3x = vel + 0.5 * dt * k2v
    k4v = accel(pos + dt * k3x, m);       k4x = vel + dt * k3v
    return (pos + dt / 6 * (k1x + 2 * k2x + 2 * k3x + k4x),
            vel + dt / 6 * (k1v + 2 * k2v + 2 * k3v + k4v))

METHODS = {"Euler": euler, "Leapfrog": leapfrog, "RK4": rk4}

def kepler_a(m_total, period_years):
    return (m_total * period_years ** 2) ** (1.0 / 3.0)

def make_system(ms, planets, incl_deg=90.0):
    m = np.array([ms] + [p["m"] for p in planets], float)
    pos = np.zeros((len(m), 3))
    vel = np.zeros((len(m), 3))
    for i, p in enumerate(planets, start=1):
        a, ph = p["a"], p.get("phase", 0.0)
        v = p.get("vfac", 1.0) * np.sqrt(G * (ms + p["m"]) / a)
        pos[i] = a * np.array([np.cos(ph), np.sin(ph), 0.0])
        vel[i] = v * np.array([-np.sin(ph), np.cos(ph), 0.0])
    M = m.sum()
    pos -= np.sum(m[:, None] * pos, axis=0) / M
    vel -= np.sum(m[:, None] * vel, axis=0) / M
    delta = np.radians(90.0 - incl_deg)
    c, s = np.cos(delta), np.sin(delta)
    R = np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]])
    return m, pos @ R.T, vel @ R.T

def run(method, m, pos, vel, dt, nsteps, store_every=1, energy_every=None):
    if energy_every is None:
        energy_every = store_every
    T, P, V = [0.0], [pos], [vel]
    TE, E, L = [0.0], [energy(pos, vel, m)], [angular_momentum(pos, vel, m)]
    for k in range(1, nsteps + 1):
        pos, vel = method(pos, vel, m, dt)
        if k % store_every == 0:
            T.append(k * dt); P.append(pos); V.append(vel)
        if k % energy_every == 0:
            TE.append(k * dt); E.append(energy(pos, vel, m)); L.append(angular_momentum(pos, vel, m))
    return dict(t=np.array(T), pos=np.array(P), vel=np.array(V),
                tE=np.array(TE), E=np.array(E), L=np.array(L))
