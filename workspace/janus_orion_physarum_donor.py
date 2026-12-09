"""Exact pure-computation sections of JANUS ESSENCE v4.0 donor.\nUpstream Git blob 0292dc03455e1b6b357d26e73a289bc9d1d7e984; neural training imports intentionally omitted.
Original user source SHA256 e0e7a7d6f62acbae18a68141c4708f9d0006679d5e58bb95f36bc74c398dcf13.
"""
import math,random
GRID_SIZE=15
RNG_SEED=4001
def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def finite(number):
    return type(number) in (float, int) and math.isfinite(number)


def solve_linear(mat, b):
    """Small SPD Laplacian with grounded sink; no NumPy dependency."""
    n = len(b)
    require(n > 0 and n <= 15 and len(mat) == n, "INVALID_LAPLACIAN_SIZE")
    a = [list(map(float, mat[i])) + [float(b[i])] for i in range(n)]
    for i in range(n):
        p = max(range(i, n), key=lambda j: abs(a[j][i]))
        require(abs(a[p][i]) > 1e-12, "PHYSARUM_DISCONNECTED_GRAPH")
        a[i], a[p] = a[p], a[i]
        div = a[i][i]
        for k in range(i, n + 1):
            a[i][k] /= div
        for j in range(i + 1, n):
            fact = a[j][i]
            for k in range(i, n + 1):
                a[j][k] -= fact * a[i][k]
    x = [0.0] * n
    for i in range(n - 1, -1, -1):
        x[i] = a[i][n] - sum(a[i][j] * x[j]
                             for j in range(i + 1, n))
    require(all(math.isfinite(k) for k in x), "NONFINITE_NETWORK_PRESSURES")
    return x


class TeroNetwork:
    """Discrete Poiseuille Q=D*(pi-pj)/L; dD/dt = |Q|-decay*D."""
    def __init__(self):
        self.n = GRID_SIZE
        self.d = [[0.0] * self.n for _ in range(self.n)]
        self.length = [[1.0] * self.n for _ in range(self.n)]
        for i in range(self.n):
            for j in range(i + 1, self.n):
                xi, yi = i % 5, i // 5
                xj, yj = j % 5, j // 5
                if abs(xi-xj) + abs(yi-yj) == 1:
                    self.d[i][j] = self.d[j][i] = 0.02
        self.last = [[0.0]*self.n for _ in range(self.n)]

    def step(self, source, sink, dt=0.08):
        require(source != sink and type(source) is int and
                type(sink) is int and 0 <= source < self.n and
                0 <= sink < self.n, "INVALID_PHYSARUM_TERMINALS")
        require(finite(dt) and 0 < dt <= 0.1, "INVALID_PHYSARUM_TIMESTEP")
        lap = [[0.0]*self.n for _ in range(self.n)]
        rhs = [0.0] * self.n
        rhs[source], rhs[sink] = 1.0, -1.0
        for i in range(self.n):
            for j in range(i+1, self.n):
                if self.d[i][j] == 0:
                    continue
                g = self.d[i][j] / self.length[i][j]
                lap[i][i] += g; lap[j][j] += g
                lap[i][j] -= g; lap[j][i] -= g
        free = [i for i in range(self.n) if i != sink]
        grounded = solve_linear([[lap[i][j] for j in free] for i in free],
                                [rhs[i] for i in free])
        pressure = [0.0] * self.n
        for i, v in zip(free, grounded):
            pressure[i] = v
        q = [[0.0]*self.n for _ in range(self.n)]
        for i in range(self.n):
            for j in range(i + 1, self.n):
                if self.d[i][j] == 0:
                    continue
                flow = self.d[i][j]*(pressure[i]-pressure[j])/self.length[i][j]
                q[i][j], q[j][i] = flow, -flow
                value = max(1e-6, self.d[i][j] + dt*(
                    abs(flow) - 0.1*self.d[i][j]))
                self.d[i][j] = self.d[j][i] = value
        require(all(abs(sum(q[i]) - rhs[i]) < 1e-7
                    for i in range(self.n)), "PHYSARUM_FLOW_NOT_CONSERVED")
        self.last = q
        return q


class JonesSwarm:
    """Bounded 5x3 particles, left/front/right sensing, evaporation/trails."""
    def __init__(self, count=28):
        require(type(count) is int and 1 <= count <= 64,
                "UNBOUNDED_PHYSARUM_PARTICLES")
        rng = random.Random(RNG_SEED)
        self.particles = [[rng.randrange(5), rng.randrange(3),
                           rng.randrange(8)] for _ in range(count)]
        self.trail = [[0.0]*5 for _ in range(3)]

    def step(self, attractant):
        require(len(attractant) == 3 and all(len(row) == 5
                for row in attractant), "INVALID_ATTRACTANT_GRID")
        self.trail = [[v*0.86 for v in row] for row in self.trail]
        directions = ((1,0),(1,1),(0,1),(-1,1),
                      (-1,0),(-1,-1),(0,-1),(1,-1))
        for p in self.particles:
            x, y, direction = p
            readings = []
            for turn in (-1,0,1):
                dx,dy=directions[(direction+turn)%8]
                nx=min(4,max(0,x+dx))
                ny=min(2,max(0,y+dy))
                readings.append((attractant[ny][nx]+
                                 0.075*self.trail[ny][nx],-abs(turn),-turn,
                                 (direction+turn)%8,nx,ny))
            _,_,_,nd,nx,ny=max(readings)
            p[:] = [nx,ny,nd]
            self.trail[ny][nx] += 0.04
        require(all(math.isfinite(v) and v>=0 for row in self.trail
                    for v in row), "NONFINITE_PHEROMONE")
        return self.trail


