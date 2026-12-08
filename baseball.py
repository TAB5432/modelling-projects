from modsim import *
import matplotlib.pyplot as plt
from numpy import pi, deg2rad
import pint

units = pint.UnitRegistry()

params = Params(
    x = 0,
    y = 1,
    angle = 45,
    speed = 40,
    mass = 145e-3,
    diameter = 73e-3,
    C_d = 0.33,
    rho = 1.2,
    g = 9.8,
    t_end = 10
)

def make_system(params):
    theta = deg2rad(params.angle)
    vx, vy = pol2cart(theta, params.speed)
    init = State(x=params.x, y = params.y, vx=vx, vy=vy)

    area = pi * (params.diameter/2) ** 2

    return System(params, init=init, area=area)

def drag_force(V, system):
    rho, C_d, area = system.rho, system.C_d, system.area

    mag = rho * vector_mag(V)**2 * C_d * area / 2
    direction = -vector_hat(V)
    f_drag = mag * direction
    return f_drag

def slope_func(t, state, system):
    x, y, vx, vy = state
    mass, g = system.mass, system.g

    V = Vector(vx, vy)
    a_drag = drag_force(V, system) / mass
    a_grav = g * Vector(0, -1)

    A = a_drag + a_grav

    return V.x, V.y, A.x, A.y

def event_func(t, state, system):
    x, y, vx, vy = state
    return x - system.wall_distance

def height_func(angle, params):
    params = params.set(angle=angle)
    system = make_system(params)

    results, details = run_solve_ivp(system, slope_func, events=event_func)

    height = results.iloc[-1].y
    return height

def range_func(angle, params):
    params = params.set(angle=angle)
    system = make_system(params)
    results, details = run_solve_ivp(system, slope_func, events=event_func)

    x_dis = results.iloc[-1].x
    return x_dis

def error_func(speed, params):
    params = params.set(speed=speed)
    optimal_height = maximize_scalar(height_func, params, bounds=[0, 90])

    return optimal_height.fun - params.wall_height

feet_to_meter = (1 * units.feet).to(units.meter).magnitude

params = params.set(
    wall_distance = 310 * feet_to_meter,
    wall_height = 37 * feet_to_meter
)

res = root_scalar(error_func, params, bracket=[30, 50])
print(res.root)

#1
"""
system = make_system(params)

results, details = run_solve_ivp(system, slope_func, events=event_func)

xlim = results.x.min(), results.x.max()
ylim = results.y.min(), results.y.max()


def draw_func(t, state):
    plt.plot(state.x, state.y, "bo")
    decorate(xlabel="X Pos/m", ylabel="Y pos/m", xlim=xlim, ylim=ylim)
"""