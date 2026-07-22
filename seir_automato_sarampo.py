import numpy as np
import matplotlib.pyplot as plt
from matplotlib import colors
from matplotlib.animation import FuncAnimation
from scipy.integrate import odeint


# 1) PARÂMETROS DO MODELO


SUSCETIVEL, EXPOSTO, INFECCIOSO, RECUPERADO = 0, 1, 2, 3

GRID_SIZE = 120                    # grade GRID_SIZE x GRID_SIZE de indivíduos
N = GRID_SIZE * GRID_SIZE          # população total representada na grade

P_INFECCAO = 0.35                  # prob. de um vizinho infeccioso transmitir o vírus/dia (~beta)
SIGMA = 1 / 5.2                    # prob. diária de E -> I (incubação média ~5,2 dias)
GAMMA = 1 / 7                      # prob. diária de I -> R (período infeccioso médio ~7 dias)

N_EXPOSTOS_INICIAL = max(1, round(N * 20 / 15_000_000))
N_INFECTADOS_INICIAL = max(1, round(N * 10 / 15_000_000))

N_DIAS = 200
SEED = 42

rng = np.random.default_rng(SEED)

# 2) INICIALIZAÇÃO DA GRADE

grid = np.zeros((GRID_SIZE, GRID_SIZE), dtype=int)  # todos suscetíveis

indices = rng.choice(N, size=N_EXPOSTOS_INICIAL + N_INFECTADOS_INICIAL, replace=False)
linhas, colunas = np.unravel_index(indices, grid.shape)

for i in range(N_EXPOSTOS_INICIAL):
    grid[linhas[i], colunas[i]] = EXPOSTO
for i in range(N_EXPOSTOS_INICIAL, N_EXPOSTOS_INICIAL + N_INFECTADOS_INICIAL):
    grid[linhas[i], colunas[i]] = INFECCIOSO


# 3) REGRAS DO AUTÔMATO CELULAR

def contar_vizinhos_infecciosos(grid):
    """Conta, para cada célula, quantos dos 8 vizinhos (Moore) estão infecciosos.
    Usa np.roll para condição de contorno periódica (grade toroidal)."""
    infeccioso = (grid == INFECCIOSO).astype(int)
    contagem = np.zeros_like(infeccioso)
    for dx in (-1, 0, 1):
        for dy in (-1, 0, 1):
            if dx == 0 and dy == 0:
                continue
            contagem += np.roll(np.roll(infeccioso, dx, axis=0), dy, axis=1)
    return contagem


def passo(grid):
    """Aplica um passo de tempo (1 dia) às regras de transição SEIR."""
    novo = grid.copy()
    vizinhos_infecciosos = contar_vizinhos_infecciosos(grid)

    # S -> E: quanto mais vizinhos infecciosos, maior a chance de exposição
    suscetiveis = grid == SUSCETIVEL
    prob_infeccao = 1 - (1 - P_INFECCAO) ** vizinhos_infecciosos
    sorteio = rng.random(grid.shape)
    novo[suscetiveis & (sorteio < prob_infeccao)] = EXPOSTO

    # E -> I
    expostos = grid == EXPOSTO
    sorteio = rng.random(grid.shape)
    novo[expostos & (sorteio < SIGMA)] = INFECCIOSO

    # I -> R
    infecciosos = grid == INFECCIOSO
    sorteio = rng.random(grid.shape)
    novo[infecciosos & (sorteio < GAMMA)] = RECUPERADO

    return novo



# 4) SIMULAÇÃO


historico = {"S": [], "E": [], "I": [], "R": []}
grids_para_animar = [grid.copy()]

for dia in range(N_DIAS):
    historico["S"].append(np.sum(grid == SUSCETIVEL))
    historico["E"].append(np.sum(grid == EXPOSTO))
    historico["I"].append(np.sum(grid == INFECCIOSO))
    historico["R"].append(np.sum(grid == RECUPERADO))

    grid = passo(grid)
    grids_para_animar.append(grid.copy())

t = np.arange(N_DIAS)



# 5) MODELO SEIR ORIGINAL (EDOs), ESCALADO PARA N DA GRADE
# Código utilizado para o projeto de Epidemiologia


def seir(y, t, beta, sigma, gamma, N):
    S, E, I, R = y
    dSdt = -beta * S * I / N
    dEdt = beta * S * I / N - sigma * E
    dIdt = sigma * E - gamma * I
    dRdt = gamma * I
    return [dSdt, dEdt, dIdt, dRdt]


beta_equivalente = P_INFECCAO * 8   # aproximação: 8 vizinhos, cada um com prob. P_INFECCAO
y0 = [N - N_EXPOSTOS_INICIAL - N_INFECTADOS_INICIAL, N_EXPOSTOS_INICIAL, N_INFECTADOS_INICIAL, 0]
resultado_ode = odeint(seir, y0, t, args=(beta_equivalente, SIGMA, GAMMA, N))
S_ode, E_ode, I_ode, R_ode = resultado_ode.T



# 6) GRÁFICO COMPARATIVO: AUTÔMATO x MODELO ORIGINAL (EDOs)


fig, axes = plt.subplots(1, 2, figsize=(14, 6))

axes[0].plot(t, historico["S"], label="Suscetíveis")
axes[0].plot(t, historico["E"], label="Expostos")
axes[0].plot(t, historico["I"], label="Infecciosos")
axes[0].plot(t, historico["R"], label="Recuperados")
axes[0].set_title(f"Autômato Celular SEIR (grade {GRID_SIZE}x{GRID_SIZE})")
axes[0].set_xlabel("Dias")
axes[0].set_ylabel("Número de indivíduos")
axes[0].legend()
axes[0].grid()

axes[1].plot(t, S_ode, label="Suscetíveis")
axes[1].plot(t, E_ode, label="Expostos")
axes[1].plot(t, I_ode, label="Infecciosos")
axes[1].plot(t, R_ode, label="Recuperados")
axes[1].set_title("Modelo SEIR original (EDOs / odeint)")
axes[1].set_xlabel("Dias")
axes[1].set_ylabel("Número de indivíduos")
axes[1].legend()
axes[1].grid()

plt.tight_layout()
plt.savefig("comparacao_seir_automato_vs_edo.png", dpi=150)
plt.close()



# 7) ANIMAÇÃO DA PROPAGAÇÃO ESPACIAL NA GRADE


cmap = colors.ListedColormap(["#d9d9d9", "#f1c232", "#cc0000", "#3d85c6"])
bounds = [-0.5, 0.5, 1.5, 2.5, 3.5]
norm = colors.BoundaryNorm(bounds, cmap.N)

FRAME_STEP = 2  # usa 1 a cada 2 dias para manter o gif leve
frames = grids_para_animar[::FRAME_STEP]

fig, ax = plt.subplots(figsize=(6, 6))
im = ax.imshow(frames[0], cmap=cmap, norm=norm)
titulo = ax.set_title("Dia 0")
ax.axis("off")


def atualizar(indice):
    im.set_data(frames[indice])
    titulo.set_text(f"Dia {indice * FRAME_STEP}")
    return [im, titulo]


anim = FuncAnimation(fig, atualizar, frames=len(frames), interval=120, blit=False)
anim.save("automato_sarampo.gif", writer="pillow", fps=10)
plt.close()

print("Simulação concluída.")
print(f"Pico de infecciosos (autômato): {max(historico['I'])} indivíduos, no dia {np.argmax(historico['I'])}")
print(f"Pico de infecciosos (EDO):      {I_ode.max():.0f} indivíduos, no dia {I_ode.argmax()}")
print(f"Taxa de ataque final (autômato): {historico['R'][-1] / N * 100:.1f}% da população")
