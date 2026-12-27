# Sinais e Sistemas

Laboratórios da disciplina **TI0143 - Sinais e Sistemas** (UFC/DETI), feitos em MATLAB e em Python no Jupyter Notebook.

Cada pasta tem duas versões do mesmo laboratório:

* **MATLAB** (`.m`): o protótipo, só com o código;
* **Python** (`.ipynb`): a versão completa, com teoria, código, gráficos e análise dos resultados.

## Laboratórios

| Lab | Tema | Conteúdo | Origem | MATLAB |
|---|---|---|---|---|
| [01](lab01_sinais_continuos_discretos/lab01_sinais_continuos_discretos.ipynb) | Sinais contínuos e discretos | Período, amostragem, partes par e ímpar, operações em áudio | Disciplina | [.m](lab01_sinais_continuos_discretos/lab01_sinais_continuos_discretos.m) |
| [02](lab02_transformacoes_tempo/lab02_transformacoes_tempo.ipynb) | Transformações no tempo | Escala, deslocamento, reflexão e ordem das operações | Disciplina | [.m](lab02_transformacoes_tempo/lab02_transformacoes_tempo.m) |
| [03](lab03_senoides_sinais_elementares/lab03_senoides_sinais_elementares.ipynb) | Senoides e sinais elementares | Cancelamento, batimento, harmônicos, impulso, degrau e exponenciais | Disciplina | [.m](lab03_senoides_sinais_elementares/lab03_senoides_sinais_elementares.m) |
| [04](lab04_convolucao_continua/lab04_convolucao_continua.ipynb) | Convolução contínua | Método gráfico, solução exata, erro numérico e propriedades | Disciplina | [.m](lab04_convolucao_continua/lab04_convolucao_continua.m) |
| [05](lab05_lti_discreto/lab05_lti_discreto.ipynb) | Sistemas LTI discretos | Convolução discreta, equações a diferenças, circuito RC e massa-mola | Complemento | [.m](lab05_lti_discreto/lab05_lti_discreto.m) |
| [06](lab06_serie_fourier/lab06_serie_fourier.ipynb) | Série de Fourier | Síntese, efeito Gibbs, espectro, potência e filtro com entrada periódica | Complemento | [.m](lab06_serie_fourier/lab06_serie_fourier.m) |
| [07](lab07_fourier_continua_filtragem/lab07_fourier_continua_filtragem.ipynb) | Transformada de Fourier | Pares, propriedades e filtragem de áudio | Complemento | [.m](lab07_fourier_continua_filtragem/lab07_fourier_continua_filtragem.m) |
| [08](lab08_dft_fft/lab08_dft_fft.ipynb) | DFT e FFT | Espectro de tons com ruído, resolução, vazamento e janelas | Disciplina | [.m](lab08_dft_fft/lab08_dft_fft.m) |
| [09](lab09_amostragem_reconstrucao/lab09_amostragem_reconstrucao.ipynb) | Amostragem e reconstrução | Nyquist, aliasing, soma de sincs e filtro anti-aliasing | Complemento | [.m](lab09_amostragem_reconstrucao/lab09_amostragem_reconstrucao.m) |
| [10](lab10_resposta_frequencia_bode/lab10_resposta_frequencia_bode.ipynb) | Resposta em frequência | Bode, ressonância, fase e atraso de grupo | Complemento | [.m](lab10_resposta_frequencia_bode/lab10_resposta_frequencia_bode.m) |
| [11](lab11_laplace/lab11_laplace.ipynb) | Transformada de Laplace | Pares, polos e zeros, frações parciais e resposta de estado zero | Disciplina | [.m](lab11_laplace/lab11_laplace.m) |
| [12](lab12_ajuste_curvas/lab12_ajuste_curvas.ipynb) | Ajuste de curvas | Função de transferência de um motor Lego por três métodos | Disciplina | [.m](lab12_ajuste_curvas/lab12_ajuste_curvas.m) |
| [13](lab13_transformada_z/lab13_transformada_z.ipynb) | Transformada z | Região de convergência, polos e zeros, inversa e filtro de 60 Hz | Complemento | [.m](lab13_transformada_z/lab13_transformada_z.m) |
| [14](lab14_motor_cc/lab14_motor_cc.ipynb) | Motor CC | Partida, efeito da indutância, corrente, velocidade e posição | Disciplina | [.m](lab14_motor_cc/lab14_motor_cc.m) |

O Lab 12 usa os dados distribuídos na disciplina, em [motor_equipe15.csv](lab12_ajuste_curvas/motor_equipe15.csv) e [motor_equipe01.csv](lab12_ajuste_curvas/motor_equipe01.csv). Nos outros, os sinais são gerados no próprio notebook, com exceção do áudio do Lab 01.

## Como executar

### Python

```
pip install -r requirements.txt
jupyter notebook
```

Os players de áudio não aparecem na página do GitHub. Para ouvir os sons, abra o notebook no Jupyter.

### MATLAB

Abra a pasta do laboratório no MATLAB e execute o arquivo `.m`. São usadas as toolboxes **Control System** e **Signal Processing**.

Os scripts também funcionam no Octave. Antes de executar, carregue os pacotes:

```
pkg load control signal
```

## Do Octave para o Python

| Octave | Python |
|---|---|
| `audioread(arquivo)` | `scipy.io.wavfile.read(arquivo)` |
| `sound(y, fs)` | `IPython.display.Audio(y, rate=fs)` |
| `flipud(y)` | `y[::-1]` |
| `heaviside(t)` | `np.where(t >= 0, 1.0, 0.0)` |
| `conv(a, b)` | `np.convolve(a, b)` |
| `filter(b, a, x)` | `scipy.signal.lfilter(b, a, x)` |
| `impulse`, `step`, `lsim` | `scipy.signal.impulse`, `step`, `lsim` |
| `residue(num, den)` | `scipy.signal.residue(num, den)` |
| `fft(x)` | `np.fft.fft(x)` |
| `c2d(sis, T)` | `scipy.signal.cont2discrete(sis, T)` |
| `d2c(sis)` | Não há função no SciPy. O Lab 12 converte os polos com `s = ln(z)/T` |
