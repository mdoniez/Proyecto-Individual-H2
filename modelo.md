# Modelo de auto-presurización de $LH_2$ con Conversión Orto-Para

## 1. Descripción del Sistema Físico y Supuestos

Actualmente, en `Cryoevap.jl` ya se encuentra implementada la simulación para estanques con líquidos criogénicos en régimen no isobárico, incluyendo en particular el caso de hidrógeno líquido puro. Lo que este proyecto busca agregar es el hecho de que el hidrógeno no es simplemente un compuesto único, sino que existe en dos isómeros de spin nuclear: el isómero **orto** ($\text{ortho-H}_2$) y el **para** ($\text{para-H}_2$).

A muy bajas temperaturas ocurre la conversión del isómero otro de forma espontánea y exotérmica para alcanzar el equilibrio termodinámico, dado que el parahidrógeno posee un menor estado energético rotacional. Por lo tanto, para realizar predicciones más acertadas del almacenamiento criogénico, es necesario incorporar este fenómeno al modelo. Resulta particularmente relevante que el calor liberado por la conversión ($\Delta H_{\text{o-p}} \approx 703\text{ kJ/kg}$) es superior al calor latente de vaporización del hidrógeno líquido ($\Delta H_{\text{vap}} \approx 446\text{ kJ/kg}$). Esto significa que la  energía liberada no solo calienta el seno del líquido, sino que induce directamente una mayor evaporación y acelera significativamente la autopresurización de un estanque cerrado sin venteo.

El modelo base de `Cryoevap.jl` considera una estratificación térmica 1D en la dirección axial $z$ y está habilitado para simular mezclas multicomponente con composiciones espacialmente homogéneas (*lumped*) dentro de cada fase. Esta arquitectura se mantiene intacta para implementar la conversión orto-para, asumiendo también una composición uniforme en todo el volumen de cada fase. Adicionalmente, se establecen los siguientes supuestos físicos:

- **Reacción exclusiva en fase líquida:** La conversión se desarrolla únicamente en el seno del líquido, donde la mayor densidad molar favorece las colisiones intermoleculares magnéticas que habilitan la reacción. De este modo, se desprecia la conversión en el vapor y en la interfase y se inyecta un término volumétrico de generación de calor únicamente en los balances de energía de cada nodo interno de la fase líquida.
- **Equivalencia termofísica e idealidad de mezcla:** Se asume que las propiedades termofísicas base son idénticas entre ambos isómeros (diferencias $< 0.3\%$ bajo $30\text{ K}$) y que la mezcla se comporta como una solución ideal ($k_{ij} = 0$) (Leachman et al., 2009).

En cuanto a los supuestos específicos para modelar la conversión orto-para, en primer lugar se asume que existe una composición de equilibrio termodinámico dependiente de la temperatura para los isómeros de hidrógeno, calculada mediante la correlación polinómica de Meagher (2009). Se calcula esta composición de equilibrio para la temperatura media del líquido, asumiendo que la estratificación térmica será suficientemente acotada. Junto a esto, se asume que el calor de reacción es constante, respaldado por la variación de menos del $0.5\%$ descrita en Leachman et al. (2009).

Luego, para la reacción propiamente tal sin catalizador, se asume que sigue una cinética de primer orden hacia el equilibrio (Jiao et al., 2024; Jeong et al., 2025, Ec. 3; parametrizada a partir de Milenko et al., 1997), donde la velocidad volumétrica de conversión es igual a una constante cinética efectiva ($k_{\text{op}} = 3.20 \times 10^{-6}\text{ s}^{-1}$) multiplicada por la densidad molar del líquido ($\rho_L$) y por la fuerza impulsora dada por la diferencia entre la fracción molar actual de ortohidrógeno y la fracción molar de equilibrio a la temperatura promedio actual del líquido ($T_{L,\text{avg}}$):


## 2. Esquema físico 
![Esquema](figs/diagrama.png)


## 3. Formulación matemática 

El modelo parte de la base ya implementada en `Cryoevap`, sin modificar las condiciones de borde ni el nodo de la interfase. A continuación se muestran las ecuaciones algebraicas utilizadas y las modificaciones a los balances de masa y energía:

- **Correlación de equilibrio termodinámico:**
<br>
Esta correlación fue definida por Meagher (2009) y citada en Jiao et al. (2024), siendo válida entre $15\ \text{K}$ y $280\ \text{K}$:

$$x_{\text{para}}^{\text{eq}}(T) = \frac{0.1}{\exp\left(-\frac{175}{T}\right) + 0.1} - 7.06 \times 10^{-9} T^3 + 3.42 \times 10^{-6} T^2 - 6.2 \times 10^{-5} T - 0.00227$$

y se obtiene $x_{\text{ortho}}^{\text{eq}}(T) = 1 - x_{\text{para}}^{\text{eq}}(T)$.


- **Reacción de conversión orto-para:**  <br>
Se utiliza la cinética de primer orden citada en Jiao et al. (2024) y Jeong et al. (2025).

$$r_{\text{conv}} = k_{\text{op}} \cdot \rho_L(\bar{T}_L) \cdot \left(x_{\text{ortho}} - x_{\text{ortho}}^{\text{eq}}(\bar{T}_{L})\right) \quad \left[\frac{\text{mol}}{\text{m}^3 \cdot \text{s}}\right]$$

   En el caso base, al definir $k_{\text{op}} = 0$, se desactiva la reacción y se recupera el comportamiento estándar ya implementado en `Cryoevap`.

- **Término fuente:** <br>
Se define el calor liberado por unidad de volumen en el líquido en base al calor de reacción de $\Delta H_{\text{o-p}} = 1417.16\ \text{J/mol}$

$$\dot{q}_{\text{rxn}} = r_{\text{conv}} \cdot \Delta H_{\text{o-p}} \quad \left[\frac{\text{W}}{\text{m}^3}\right]$$

- **Balance molar por especie en la fase líquida:**

$$\rho_L V_L \frac{dx_{para}}{dt} = (x_{para} - y_{para}^{eq})\dot{B}_L + r_{\text{conv}} V_L$$
$$\rho_L V_L \frac{dx_{ortho}}{dt} = (x_{ortho} - y_{ortho}^{eq})\dot{B}_L - r_{\text{conv}} V_L$$

Pero en `Cryoevap` se debe implementar como conservación total en tanque cerrado en `dae_system_LV_non_isobaric.jl`:

$$\frac{d(N_L x_{\text{para}})}{dt} + \frac{d(N_V y_{\text{para}})}{dt} = r_{\text{conv}} V_L$$
$$\frac{d(N_L x_{\text{ortho}})}{dt} + \frac{d(N_V y_{\text{ortho}})}{dt} = -r_{\text{conv}} V_L$$

- **Balance de energía en nodos internos de la fase líquida:**
<br>
El término fuente se añade en los nodos internos del líquido ($i \in \{2, \dots, n_L - 1\}$) en `liquid_1D.jl`

$$\frac{dT_{L,i}}{dt} = \frac{\partial T_L}{\partial z}\frac{dz}{dt} + \alpha_L \frac{\partial^2 T_L}{\partial z^2} + \frac{\alpha_L}{k_L}\left(S_{\text{wall},i} + S_{\text{bot}} - S_{b,i} + \dot{q}_{\text{rxn}}\right)$$


## 4. Resolución y métodos numéricos 

Para el desarrollo y análisis del modelo se generaron tres conjuntos de archivos: la suite de pruebas unitarias (`test_ortho_para.jl`), el análisis de verificación y validación (`verificacion_y_validacion.ipynb`) y el barrido paramétrico para Magallanes (`barrido_magallanes.ipynb`).

Para verificar el modelo y evitar tocar la base de código antes de tener criterios claros, se creó la suite de pruebas `test_ortho_para.jl`. Este archivo reúne cinco bloques de pruebas que evalúan el límite pasivo frente a hidrógeno puro con la simulación ya existente, la conservación molar y el cierre de fracciones, la evolución cinética hacia el equilibrio termodinámico de Meagher y la estabilidad adiabática, el efecto exotérmico en la temperatura y presión del estanque, y la compatibilidad de las derivadas con `ForwardDiff`.

En `verificacion_y_validacion.ipynb`. Actualmente, `Cryoevap` está formulado para cilindros verticales de sección transversal constante $A_T = \pi (D/2)^2$, donde las alturas de cada fase se calculan dinámicamente como $L_{\text{wet}} = V_L / A_T$ y $L_{\text{dry}} = V_V / A_T$. En este archivo se crea una función ``setup_equivalent_tank``, con la que se busca adaptar estanques de distintas geometrías al dominio cilíndrico vertical 1D. Se calcula el área de transferencia en base al diámetro entregado y el área superficial en base al diámetro y la altura, instanciando Tank con pared delgada ($d_i = d_o = D$) y $U = 0$ temporalmente. Para este tanque se definen $n_z$ nodos por fase, integración "trapezoidal", mezcla "H2_ortho_para" con PengRobinson, régimen cerrado (open_tank = false) y temperatura inicial de saturación $T_0$ a partir de $P_0$. También se activan la transferencia convectiva "Robin" en tapa y fondo y se fija $k_{\text{op}} = 0.0$ por defecto. Finalmente se despeja el coeficiente global uniforme que iguala la potencia térmica ingresada en $t = 0$ con la potencia experimental de referencia de la siguiente forma:

$$U_{\text{eff}} = \frac{\dot{Q}_{\text{target}}}{A_{\text{cyl}} \cdot (T_{\text{air}} - T_0)}$$

y se fija $U_L = U_V = U_{\text{bot}} = U_{\text{roof}} = U_{\text{eff}}$ con $Q_{\text{slab}} = 0$.

Antes de iniciar con la verificación con datos experimentales, se realizó un estudio de independencia de malla 1D y conservación molar en el tanque que ya se encuentra implementado en `Cryoevap`, que es el `tanque H2_Appel`, con la reacción orto-para activa ($x_{p,0} = 0.99$, $k_{\text{op}} = 3.20 \times 10^{-6}\ \text{s}^{-1}$). Se ejecutó exactamente la misma simulación duplicando el número de nodos verticales en líquido y vapor, tomando una malla fina de $n_z = 200$ como referencia.  Con $50$ nodos se genera un error de $1.12\%$ en la tasa de evaporación $\dot{B}_L$. Al pasar a $n_z = 100$, el error en $\dot{B}_L$ cae a $0.0675\%$, justificando elegir $n_z = 100$ como malla óptima para todo el barrido de Magallanes. También se verifica que para los tres tamaños de malla considerados, el error relativo máximo de la conservación molar global se mantiene por debajo de $0.0008\%$, demostrando que el acoplamiento de la reacción en dae_system_LV_non_isobaric.jl conserva la masa del sistema consistentemente.

Para verificar el comportamiento del modelo frente a datos experimentales con la reacción desactivada ($k_{\text{op}} = 0$), primero se emplearon las mediciones de NASA K-Site (Van Dresar et al., 1992) para un tanque elipsoidal achatado de $4.89\ \text{m}^3$, donde se reportan las tasas de autopresurización experimental y el límite teórico homogéneo para distintos niveles de llenado y flujos de calor. Se observa que el modelo 1D reproduce adecuadamente el límite homogéneo en llenado alto y captura la tendencia no monótona con el llenado, aunque en llenados bajos se obtienen valores inferiores al límite homogéneo. Esto se explica porque en los ensayos de NASA el flujo $q''$ fue constante, mientras que en `setup_equivalent_tank` se usa la condición convectiva de Robin calibrada en $t = 0$. Al haber mayor proporción de pared seca, el vapor se calienta ($T_V(z) > T_0$), reduciendo el gradiente $(T_{\text{air}} - T_V(z))$ y disminuyendo la potencia térmica real ingresada durante el ensayo respecto al flujo constante experimental.

Luego se realiza otra comparación con los datos de Wolf et al. (2025/2026). Estos datos corresponden a un semirremolque de hidrógeno líquido de $56.54\ \text{m}^3$ en ruta, con un tramo en el que el camión se encuentra en movimiento y otro en el que se encuentra detenido. Se observa en los resultados que el modelo sigue de forma cercana los datos del primer tramo, pero diverge para el camión detenido. Esto se debe a que no se modela la convección en el tanque, por lo que el líquido se calienta de forma casi pareja, excepto por una película muy fina cerca de la interfase. Por esto, la simulación produce el mismo efecto termodinámico que el mezclado mecánico para el caso de este tanque que se trata de un cilindro horizontal. Luego, cuando está detenido, el área interfacial de la simulación es mucho menor a la real, por lo que se subestima la evaporación y la presurización que esta conlleva. 


Finalmente, se creó un tercer archivo `barrido_magallanes.ipynb` para evaluar el efecto de la composición de la mezcla y los niveles de llenado en el holding time para la exportación de hidrógeno líquido desde magallanes.

En este, se define un tanque de $40\,000\ \text{m}^3$ y $P_0 = 1\ \text{atm}$, con lo que se busca representar la escala industrial de buques exportadores intercontinentales (ej. diseños KHI / Wang et al., 2024). Además, a presión atmosférica se y $T_0 \approx 20.3\ \text{K}$ se tiene que $x_p^{\text{eq}} \approx 0.998$, por lo que toda mezcla comercial ($x_{p,0} \le 0.995$) libera calor exotérmico real durante el viaje.

También se considera un tanque más pequeño de $1250\ \text{m}^3$ con $\text{Maximum Allowable Working Pressure (MAWP)} = 501.3\ \text{kPa}$ como referencia piloto basada en el Suiso Frontier para contrastar tanques pequeños de alta presión frente a tanques comerciales de gran volumen y baja $\text{MAWP}$ ($125\text{–}200\ \text{kPa}$).

Se evalúa que a un $k_{op} = 3.2e-6$, pasar de una pureza inicial de para-hidrógeno de $0.995$ a $0.980$ implica una reducción de prácticamente la mitad del holding time de 10 a 5 días para una MAWP de $150$ kPa. Así, ningún caso base con $LF_0 = 0.95$ y $\text{MAWP} \le 200\ \text{kPa}$ completa cerrado los viajes a Rotterdam ($18.5\ \text{días}$) ni Yokohama ($24.0\ \text{días}$), exigiendo venteo o cambios en las condiciones de transporte.

También se evaluan los efectos de la aislación (variando el coeficiente de transferencia global $U$) y los cambios en la temperatura ambiente, obteniendo que variar $U$ entre $0.0043$ y $0.0189\ \text{W/(m}^2\cdot\text{K)}$ modifica $dP/dt$ considerablemente, mientras que pasar del clima de Punta Arenas ($279.7\ \text{K}$) al límite IGC ($318.15\ \text{K}$) cambia $t_{\text{hold}}(150\ \text{kPa})$ en solo $0.91\ \text{días}$ ($8.94$ vs. $8.03\ \text{días}$).

### Problemas numéricos
Durante el desarrollo y la ejecución de horizontes largos en los scripts se mantuvieron intactos el integrador principal, la malla 1D y el esquema de diferenciación automática. No obstante, surgieron algunas incidencias:

- El esquema binario original de Cryoevap.jl cerraba $T_{\text{sat}}$ mediante el equilibrio flash de Peng-Robinson e inicializaba el punto de burbuja con ``initial_conditions_mix``. Al usar dos isómeros de propiedades idénticas cerca del punto crítico, el sistema resultaba mal condicionado y las iteraciones probaban estados no físicos, lanzando DomainError en sqrt(T) y log10(P). Para solucionarlo se trató la mezcla de isómeros como un fluido pseudo-puro, definido por ``is_isomer_mixture``, se fijó $K = 1$ ($y = x$) y se cerró $T_{\text{sat}}$ con la ecuación de Antoine tanto en dae_system_LV_non_isobaric.jl como en initial_conditions_mix (Tank_module.jl), incorporando además restricciones de dominio (max(T, 1e-12), max.(Tr, 0)) en PengRobinson.jl y x_para_eq.

- En los tests, se obtuvieron algunos problemas de tolerancia, por lo que se ajustó $rtol$ a $1e-5$

- En escenarios con alto llenado inicial o fuerte calentamiento, la expansión térmica del líquido agota el volumen de vapor, por lo que se implementó el envoltorio ``dae_nonisobaric_guarded`` para forzar el rechazo del paso en caso de valores no físicamente posibles.
