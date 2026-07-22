# cellularautomata
# Autômato Celular SEIR para Simulação da Transmissão do Sarampo

Este projeto implementa um modelo **SEIR baseado em Autômato Celular** para simular a propagação espacial do sarampo em uma população distribuída em uma grade bidimensional. O objetivo é comparar essa abordagem com o modelo **SEIR clássico baseado em Equações Diferenciais Ordinárias (EDOs)**.

O projeto foi desenvolvido como complemento ao estudo de modelagem epidemiológica, demonstrando como a estrutura espacial da população influencia a dinâmica de transmissão da doença.

---

## Modelo Epidemiológico

Cada indivíduo é representado por uma célula de uma grade 2D e pode assumir um dos quatro estados do modelo SEIR:

| Estado | Código | Descrição |
|---------|:------:|-----------|
| Suscetível | 0 | Indivíduo saudável e suscetível à infecção |
| Exposto | 1 | Infectado, porém ainda não infeccioso |
| Infeccioso | 2 | Capaz de transmitir o vírus |
| Recuperado | 3 | Recuperado e imune |

---

## Funcionamento

A população é representada por uma grade de:

```
120 × 120 = 14.400 indivíduos
```

Cada dia da simulação corresponde a um passo do autômato celular.

### Transmissão

Cada indivíduo suscetível verifica os **8 vizinhos da vizinhança de Moore**.

A probabilidade de infecção é dada por

\[
P = 1 - (1-p)^k
\]

onde

- **p** é a probabilidade de transmissão por vizinho;
- **k** é o número de vizinhos infecciosos.

Quanto maior o número de vizinhos infectados, maior a probabilidade de exposição.

---

## Transições entre estados

As mudanças de estado seguem o modelo SEIR clássico:

```
S → E
```

Infecção por contato com vizinhos.

```
E → I
```

Probabilidade diária

```
σ = 1 / 5.2
```

(período médio de incubação de aproximadamente 5,2 dias)

```
I → R
```

Probabilidade diária

```
γ = 1 / 7
```

(período infeccioso médio de aproximadamente 7 dias)

---

## Comparação com o Modelo Clássico

Além do autômato celular, o projeto também resolve numericamente o modelo SEIR tradicional utilizando **SciPy (odeint)**.

Os dois modelos utilizam os mesmos parâmetros epidemiológicos, permitindo comparar:

- evolução temporal dos compartimentos;
- pico epidêmico;
- tempo até o pico;
- taxa de ataque final.

---

## Estrutura Espacial

O autômato utiliza:

- vizinhança de Moore (8 vizinhos);
- condição de contorno periódica (grade toroidal).

Dessa forma, indivíduos nas bordas continuam possuindo oito vizinhos, evitando efeitos artificiais nas extremidades da grade.

---

## Resultados Gerados

A simulação produz dois arquivos principais.

### 1. Comparação entre os modelos

```
comparacao_seir_automato_vs_edo.png
```

Mostra lado a lado:

- evolução temporal do Autômato Celular;
- evolução do modelo SEIR clássico (EDOs).

---

### 2. Animação da epidemia

```
automato_sarampo.gif
```

Animação da propagação espacial do vírus.

Legenda:

- Cinza → Suscetível
- Amarelo → Exposto
- Vermelho → Infeccioso
- Azul → Recuperado

---

## Tecnologias Utilizadas

- Python 3
- NumPy
- SciPy
- Matplotlib

---

## Instalação

Clone o repositório

```bash
git clone https://github.com/grsmth/cellularautomata.git
```

Entre na pasta

```bash
cd nome-do-repositorio
```

Instale as dependências

```bash
pip install numpy scipy matplotlib
```

---

## Execução

Execute

```bash
python seir_automato_sarampo.py
```

Ao final da simulação serão exibidos no terminal:

- pico de infecciosos (Autômato);
- pico de infecciosos (EDO);
- taxa de ataque final.

Os gráficos serão salvos automaticamente (PNG e GIF)

---
- propagação espacial mais realista.

Esses resultados ilustram a importância da estrutura espacial na modelagem de doenças infecciosas.
