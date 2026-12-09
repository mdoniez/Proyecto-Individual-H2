# Cryoevap.jl — Autopresurización No Isobárica de $\text{LH}_2$ con Conversión Orto-Para

> **Proyecto 21** — IIQ3843: Procesamiento de Hidrógeno para Energías Sostenibles
> **Software base:** [`Cryoevap.jl`](https://github.com/Ignacio-TG/Cryoevap-Julia)

---

## 1. Contexto y Motivación en la Transición Energética

En plena transición energética, Chile tiene una oportunidad histórica para posicionarse a escala global mediante la producción de hidrógeno verde en la Región de Magallanes (Ministerio de Energía, 2026; proyecto HNH Energy, 2026), pero el verdadero cuello de botella no es producirlo, sino transportarlo de forma segura a ultramar. Cuando pensamos en exportar hidrógeno líquido ($\text{LH}_2$) desde Magallanes por barco hacia mercados como Rotterdam ($18.5\ \text{días}$) o Yokohama/Busan ($24.0\ \text{días}$), solemos creer que el único enemigo es el calor que entra desde afuera al almacenar un fluido criogénico a $20\ \text{K}$. Sin embargo, en un tanque cerrado que busca navegar sin ventear gas (*zero-BOG*), el líquido en sí mismo puede sobrepresurizar el estanque en pleno viaje.

El hidrógeno existe en dos isómeros nucleares —**orto** y **para**— donde el orto-hidrógeno tiene un estado de mayor energía rotacional. El remanente de orto-hidrógeno que queda tras la licuefacción se convierte espontáneamente en para-hidrógeno dentro del líquido, liberando $1417.16\ \text{J/mol}$ ($703\ \text{kJ/kg}$; Leachman et al., 2009; Jiao et al., 2024), que es incluso más energía de la necesaria para vaporizar el líquido ($\sim 446\ \text{kJ/kg}$), calentándolo y disparando la presión interna. En viajes de varias semanas, el calor ambiental más esta fuente interna inducen autopresurización no isobárica transiente que agota el tiempo de retención seguro (*holding time*) antes de alcanzar la presión máxima admisible ($\text{MAWP}$). Si se alcanza la $\text{MAWP}$, se fuerza el venteo: perder un $0.2\text{–}0.4\%/\text{día}$ equivale a decenas de toneladas de combustible de alto valor y, más crítico aún, ventear hidrógeno en altamar bajo condiciones australes es inviable por su amplio rango de inflamabilidad y mínima energía de ignición, convirtiendo la navegación *zero-boil-off* en una exigencia absoluta. Este proyecto acopla dicha cinética en el modelo no isobárico de `Cryoevap.jl` ya desarrollado para cuantificar cuánto reduce este fenómeno el *holding time* seguro del estanque.

---

## 2. Resultado Principal: Impacto en el *Holding Time* (Ruta Magallanes)

![Autopresurización y Holding Time en exportación marítima de LH2 desde Magallanes](figs/fig1_principal_holding_time.png)

Para un buque comercial de $40\,000\ \text{m}^3$ ($LF_0 = 0.95$, $U = 0.010\ \text{W/(m}^2\cdot\text{K)}$, $T_{\text{air}} = 298.15\ \text{K}$, $k_{\text{op}} = 3.2\times 10^{-6}\ \text{s}^{-1}$) con $\text{MAWP} = 150\ \text{kPa}$, una pureza comercial estándar de $x_{p,0} = 0.99$ reduce el *holding time* en **19,8%** respecto al caso pasivo (de $10.57$ a $8.48\ \text{días}$), mientras que caer a $x_{p,0} = 0.98$ lo recorta casi a la mitad ($5.33\ \text{días}$) y en el mínimo normativo OMI ($x_{p,0} = 0.95$) desploma el tiempo seguro a $1.87\ \text{días}$ con llenado hidráulico total al día $5.08$.]

---

## 3. Resumen de Modificaciones al Código (`Cryoevap.jl`)

La formulación física completa, supuestos y ecuaciones de gobierno se detallan en **[`modelo.md`](modelo.md)**. A nivel de arquitectura en Julia (v1.11.5):

- **Base de datos termofísica (`src/thermo/`):** Se incorporaron las especies `para-H2` y `ortho-H2` y la mezcla `"H2_ortho_para"` en los archivos CSV de parámetros (`PR_LNG.csv`, `MW.csv`, `Antoine_parameters.csv`, `LNG_mixcomp.csv`, `PRKijtable.csv` con $k_{ij} = 0$).
- **Estructura `Tank` y sensibilidad (`src/tank/` y `src/model/sensitivity.jl`):** Se añadieron `k_op` y `dH_op`, la función `set_ortho_para_params!` y el soporte de diferenciación automática (`ForwardDiff.Dual`) para `:k_op`.
- **Balances acoplados (`src/model/`):**
  - `dae_system_LV_non_isobaric.jl`: Acoplamiento de la tasa molar de conversión $r_{\text{conv}}$ en el balance de especies de la fase líquida y tratamiento pseudo-puro de isómeros ($K_i = 1$, saturación por Antoine).
  - `liquid_1D.jl`: Inyección uniforme del término fuente volumétrico $\dot{q}_{\text{rxn}} = r_{\text{conv}} \cdot \Delta H_{\text{o-p}}$ en los nodos internos de temperatura del líquido.


## 4. Conclusiones y trabajo futuro

La extensión del modelo no isobárico de `Cryoevap.jl` con cinética de autoconversión orto-para en la fase líquida muestra que el calor exotérmico que se genera, reduce de forma apreciable el *holding time* sin venteo en la exportación de $\text{LH}_2$ desde Magallanes. En un buque comercial de $40\,000\ \text{m}^3$ ($LF_0 = 0.95$, $U = 0.010\ \text{W/(m}^2\cdot\text{K)}$, $\text{MAWP} = 150\ \text{kPa}$), pasar del caso pasivo sin conversión ($10.57\ \text{días}$) a una pureza inicial de $x_{p,0} = 0.99$ recorta el tiempo seguro en un $19.8\%$ ($8.48\ \text{días}$), y a $x_{p,0} = 0.98$ lo reduce casi a la mitad ($5.33\ \text{días}$). Dado que estas simulaciones entregan solo una aproximación del *holding time* y ningún caso base con $LF_0 = 0.95$ y $\text{MAWP} \le 200\ \text{kPa}$ completa cerrado viajes de largo alcance, resultados que permitan validar la operación transoceánica requieren mayor detalle y combinar buena aislación y menor llenado inicial con gestión activa del *boil-off gas* (BOG).

Como trabajo futuro, conviene inicialmente extender la geometría del tanque y la malla 1D a estanques esféricos o cilíndricos horizontales reales, que poseen datos experimentales para la comparación.


## Declaración de uso de Inteligencia Artificial

- [x] Se utilizó IA generativa como apoyo para programación, depuración y estructuración de código.
- [x] El texto descriptivo, análisis de resultados y conclusiones fueron redactados por la autora y pulidos con ayuda de la IA.

| Herramienta / Modelo | Uso específico | Archivos / Etapas |
| :--- | :--- | :--- |
| Antigravity | Generación y depuración de código en Julia, implementación de pruebas TDD y scripts de simulación/figuras | `src/`, `scripts/`, `results/`, `figs/` |
| Gemini | Aclaración de ideas generales del proyecto, discusión conceptual y organización de estructura de trabajo, además de pulir el texto redactado | Planificación y aclaración de ideas del proyecto |

**Reflexión crítica:**  
Al trabajar con asistencia de IA en la generación de código y la aclaración de ideas del proyecto, detecté que las propuestas iniciales tendían a asumir comportamientos genéricos —como el tratamiento binario estándar de fases o la suposición de que las pruebas y simulaciones funcionarían sin ajustes en escenarios extremos— que requerían contraste directo con la física del sistema y la lógica de `Cryoevap.jl`. Revisar cada salida, verificar las unidades y restricciones del modelo, y ajustar las implementaciones y pruebas de forma iterativa permitió evitar errores de interpretación y asegurar que el código y el análisis respondieran fielmente al problema físico estudiado. No utilicé texto generado directamente por la IA, pero sí me ayudó a entender los resultados y códigos entregados por Antigravity, lo que me permitió realizar el trabajo con menor tiempo perdido buscando información y poder centrarme en que se entendiera el procedimiento realizado.