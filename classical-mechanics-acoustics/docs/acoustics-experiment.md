# Experimento separado de elasticidad y acústica

Esta carpeta es una copia independiente de `classical-mechanics`, con su propio
repositorio Git. `main` conserva el punto de partida; el trabajo nuevo está en
`experiment/elastic-acoustics`. No hay un remoto configurado ni enlaces de archivos
a la carpeta original. Los directorios de compilación se generaron de nuevo.
`source-snapshot.json` registra las huellas SHA-256 de las fuentes y los recursos
originales en el momento de la copia.

## Escuchar la escena en tiempo real

```sh
cd classical-mechanics-acoustics
./machina view --view gearing --finish crystal
```

El sonido se calcula mientras evoluciona el mecanismo. **Mute sound** y
**Sound volume** controlan únicamente la reproducción. **Pause** congela la
dinámica rígida y la vibración, y vacía la cola de audio. **Reset** reinicia ambas.
**Step** avanza un intervalo físico de 1/240 s mientras permanece pausado; no
reproduce una cola de audio. Cambiar el par o la velocidad objetivo de la
manivela cambia las cargas y el sonido. **Time scale** acelera o ralentiza el
tiempo físico, incluido el tono de las vibraciones.

La reproducción mono de 48 kHz sirve de reloj. Un hilo de trabajo evoluciona
la mecánica y la vibración en bloques de 200 muestras; el visor lee estados
completos. La cola objetivo contiene unos 17 ms, además del búfer del dispositivo.
El mecanismo puede mostrarse unos milisegundos por delante de lo que se oye.
Una caída de cuadros no bloquea el cálculo de sonido. El listener físico está
fijo, frente a la tapa a un metro: mover la cámara no lo mueve.

```sh
./machina view --audio-volume .35
./machina view --audio-capture output/live-scene.wav
./machina view --silent
```

La captura guarda las muestras encoladas, incluidos volumen y silencio, al cerrar
el visor. Se limita a los primeros 120 segundos de audio encolado; una pausa no
añade muestras de silencio al archivo. **Sound observations** muestra presión,
energía vibratoria, cola, coste de cálculo y muestras limitadas. También muestra
el nombre de cada engrane, su frecuencia de paso de dientes y su carga
transmitida; esos datos permiten relacionar el sonido con el mecanismo. La ganancia
máxima de reproducción es explícita: 5 000 000 Pa⁻¹ multiplicados por el volumen.
Se suavizan sus cambios y se limita la salida a ±0.95 para evitar saturación;
esto pertenece al adaptador, no a la física.

## Física añadida a la escena

Se conserva la evolución rígida con engranamientos ideales. El solver ahora
devuelve los impulsos transmitidos por cada engrane. Su cociente por el intervalo
es la carga media que excita un modelo local de elasticidad:

\[
\mu_i\ddot x_i+c_i(t)\dot x_i+k_i(t)x_i=F_i(t).
\]

La masa reducida se calcula con los radios y momentos de inercia, incluido el
portador. Cada diente se aproxima por una viga en voladizo con
\(k=3EI/L^3\). Dos dientes en contacto se combinan en serie. El paso de los
dientes se obtiene de los ángulos físicos, la orientación del primer diente y
la dirección de contacto entre centros; el número de pares activos alterna
entre uno y dos según una relación de contacto de geometría involuta idealizada.
La entrada y salida se suavizan sobre una fracción de paso del 0.015.
No se reproduce un WAV ni se programa una secuencia de chasquidos.

Las hipótesis explícitas son un ángulo de presión de 20°, longitud del diente
de 2.25 módulos, anchura de π/2 módulos, Young de 100 GPa, amortiguamiento local
de 0.03 y desalineación axial de 0.02 rad. Son parámetros ilustrativos; la
involuta y la viga no reproducen los dientes históricos ni los dientes del mesh
decorativo. El modelo local es bilateral: no resuelve pérdida de contacto,
holgura, rozamiento seco ni impacto de flancos.

La fluctuación de fuerza respecto a la carga media excita la tapa a través de
las posiciones de los cojinetes. La pequeña desalineación axial representa su
transferencia al movimiento de flexión. Se aproximan las dimensiones de la tapa
con una placa de bronce de 184 × 314 × 2 mm, simplemente apoyada, sin orificios,
y nueve modos impares de flexión. No se representan la caja de madera, los
engranajes como sólidos elásticos tridimensionales ni las frecuencias propias
de cada rueda. Cambiar el acabado visual a Crystal no cambia este material físico.

La presión procede del integral de Rayleigh retardado sobre la superficie de
la tapa, mediante cuadratura espacial y retardos fraccionarios. Incluye el
tiempo de propagación y la diferencia de fase entre puntos. Se conserva la
aproximación de pantalla rígida infinita, sin carga del aire sobre el sólido.

Esta conexión es **unidireccional**: la vibración local y la tapa todavía no
devuelven fuerzas al modelo rígido. Su energía no constituye un balance cerrado
de la escena completa. Para mantener una carga física al girar, esta versión
experimental incluye cojinetes viscosos de 10⁻⁶ N·m·s/rad en cada eje; el control
de par debe vencer esa resistencia. Con esos parámetros y sin carga no aparece
sonido; con carga pueden existir transitorios incluso si una rueda no gira.

La evolución numérica usa subflujos exactos con coeficientes constantes por
subpaso y sobremuestreo adaptado a las frecuencias locales. La rigidez se
evalúa en la fase continua de cada subpaso; los coeficientes se reutilizan
únicamente cuando la rigidez no cambia. Las cargas se interpolan entre pasos
mecánicos y los ángulos mediante interpolación cúbica con las velocidades
físicas. Son aproximaciones numéricas separadas de los objetos y sus leyes.

| Módulo | Responsabilidad nueva |
|---|---|
| `mechanics_gear_elastic` | Objetos físicos de engrane elástico, vigas y tapa; leyes de rigidez y energía. |
| `mechanics_sound_evolution` | Modos rectangulares, evolución local y cuadratura de radiación retardada. |
| `mechanics_live_audio` | Hilo de trabajo, comandos, reloj SDL y adaptación de presión a reproducción. |

Para generar una muestra de la misma escena sin ventana:

```sh
./machina scene-sound --duration 4 --output output/scene-sound.wav
afplay output/scene-sound.wav
```

## Diagnóstico del tic-tac periódico

El mayor aporte del tic en la prueba de diez segundos correspondía al engrane
**b2 / c1**. La versión anterior elegía la rigidez de una tabla de 1024 fases:
cada cambio de celda podía introducir saltos de fuerza que excitaban la tapa.
Incluso un engrane inmóvil, cargado y colocado en equilibrio emitía un transitorio
artificial de 1.8 × 10⁻⁹ Pa. La evaluación continua elimina ese fallo; las pruebas
cubren posiciones en las rampas de entrada y salida de dientes y en sus mesetas.

También se corrigió la fase de cada contacto: ahora usa la orientación física
del diente y la dirección entre centros. Dos contactos de una misma rueda ya no
reciben necesariamente la misma fase. La geometría visible conserva su posición.

En la comparación de b2 / c1, con la misma carga, ganancia y ventana de 2 a 10 s,
la amplitud RMS bajó de 0.007105 a 0.00003175, unas 224 veces. Esta reducción
corrige un artefacto numérico; no valida el timbre contra un mecanismo real.
La salida es más tenue y conserva las limitaciones de contacto, rozamiento y
holgura descritas arriba. No se añadió una grabación ni una secuencia de golpes.

Para identificar o aislar una fuente sin alterar la dinámica rígida:

```sh
./machina scene-sound --list-meshes
./machina scene-sound --mesh 1 --duration 10 --output output/b2-c1.wav --csv output/b2-c1.csv
afplay output/b2-c1.wav
```

El CSV registra por bloque la presión RMS y máxima, además de la carga, fase y
frecuencia de paso de cada engrane. `--mesh` anula las otras excitaciones
acústicas; el tren rígido completo sigue evolucionando.

## Experimento inicial de placa circular

En este Mac los ejecutables ya están compilados:

```sh
cd classical-mechanics-acoustics
./machina acoustic --output output/brass-plate.wav --csv output/brass-plate.csv
afplay output/brass-plate.wav

./machina acoustic --material steel --output output/steel-plate.wav
afplay output/steel-plate.wav
./machina acoustic --material aluminium --output output/aluminium-plate.wav
afplay output/aluminium-plate.wav
./machina acoustic --help
```

Las tres muestras ya están en `output/`. Para cambiar el tamaño, por ejemplo:

```sh
./machina acoustic --radius .05 --output output/larger-plate.wav
afplay output/larger-plate.wav
```

Una placa mayor tiene frecuencias menores. Las constantes de latón, acero y
aluminio son ejemplos, no mediciones de una aleación concreta. Se utiliza la misma
pérdida modal en los tres casos: la comparación no predice sus diferencias reales
de amortiguamiento.

El WAV es mono PCM de 16 bits a 48 kHz. `--gain` controla únicamente la amplitud de
reproducción; el CSV conserva la presión en pascales, la deformación en metros y
la energía en julios. No hay normalización automática. El programa rechaza una
salida que saturaría; permite ajustar `--gain` o `--impulse` explícitamente.
La escucha en altavoces no está calibrada para reproducir pascales físicos.

Este experimento inicial se ejecuta independientemente del visor y continúa
siendo útil para verificar las leyes y escuchar una excitación aislada.

## Objetos, leyes y evolución

| Módulo | Objetos o función |
|---|---|
| `mechanics_elastic` | `ElasticMaterial`, `ClampedCircularPlate`, `AxisymmetricMode`, `VibrationalModel`, `VibrationalState`, `NormalForcePulse`; rigidez, fuerzas y energía. |
| `mechanics_modal_numerics` | `analyse_modes`, formas modales y `evolve_step` con `DampedModalExact`. |
| `mechanics_acoustics` | `AcousticMedium`, `AxialListener`, `BaffledPlateRadiation`; presión radiada y retardo. |
| `mechanics_audio_adapter` | `write_wav`: convierte presión física a muestras con una ganancia explícita. |
| `mechanics_plate_sound` | Experimento de terminal: configura los objetos, aplica la carga y escribe observaciones. |

Los modelos y estados son estructuras. Las leyes no conocen Filament, SDL ni WAV.
La selección del integrador pertenece al módulo numérico:

```cpp
auto next = mechanics::numerics::evolve_step(
    model, state, dt, generalized_forces,
    mechanics::numerics::DampedModalExact{});
```

El estado contiene tiempo, desplazamientos modales y momentos conjugados. Cada
modo satisface la ley de un oscilador elástico amortiguado:

\[
m_i\ddot q_i+2\zeta_i\omega_i m_i\dot q_i+m_i\omega_i^2q_i=F_i(t).
\]

El integrador evoluciona exactamente esta ecuación para una fuerza constante
durante cada paso. La fuerza variable se aproxima por su valor en el punto medio;
la evolución completa con esa carga tiene error de discretización.

Se aplica una fuerza externa centrada, con un pulso de media onda sinusoidal de
0.5 ms iniciado a los 0.1 s. Su integral es el impulso indicado en N·s. El contacto
con un martillo no se resuelve en este experimento.

## Modelo físico y límites

La pieza es una placa circular delgada, homogénea e isótropa, con todo el borde
empotrado. Se conservan los tres primeros modos axisimétricos de flexión. Sus
frecuencias y masas modales se calculan a partir del radio, espesor, densidad,
módulo de Young y coeficiente de Poisson. No hay frecuencias de audio prefijadas
por material. La rigidez de flexión es
\(D=Eh^3/[12(1-\nu^2)]\), y
\(\omega_i=\lambda_i^2\sqrt{D/(\rho h)}/a^2\).

Las raíces se obtienen de
\(J_0(\lambda)I_1(\lambda)+J_1(\lambda)I_0(\lambda)=0\), que impone
desplazamiento y pendiente nulos en el borde. La forma modal se normaliza a uno
en el centro; la masa y el área modales se calculan por cuadratura. Las funciones
de Bessel, la búsqueda de raíces y la cuadratura están implementadas aquí, sin
una biblioteca numérica de producción.

La presión procede de la aceleración de la superficie, mediante la aproximación
de campo lejano del integral de Rayleigh: placa en una pantalla rígida infinita,
oyente sobre su eje y radiación hacia un semiespacio.

\[
p(t+d/c)=\frac{\rho_{aire}}{2\pi d}
\sum_i\left(\int_A\phi_i\,dA\right)\ddot q_i(t).
\]

Se incluye el retardo de propagación. El programa comprueba la distancia y la
diferencia de fase estimada a través de la placa para esta aproximación.
No se discretiza un campo de aire tridimensional ni se realimenta la carga
acústica al sólido. La pérdida modal es un parámetro explícito.

Esta prueba supone pequeñas deformaciones y elasticidad lineal. La ejecución
por defecto produce una deformación central máxima de aproximadamente 0.26 µm,
frente a un espesor de 800 µm. Excitaciones grandes dejan de justificar este
modelo. Tampoco se representan los modos omitidos ni su radiación.
Se rechazan placas demasiado gruesas para la aproximación y frecuencias demasiado
próximas a Nyquist; la carga debe durar al menos cuatro muestras.

Todavía no es el sonido de un engranaje libre o montado en un eje. No incluye
dientes, contacto, holgura, fricción, cojinetes ni resonancias de la caja. El
siguiente experimento puede combinar movimiento rígido y deformación modal de
dos ruedas, excitadas por fuerzas de contacto físicamente calculadas.

## Compilación y verificación

```sh
cmake --preset acoustics
cmake --build --preset acoustics
ctest --preset acoustics
cmake --preset acoustics-sanitizers
cmake --build --preset acoustics-sanitizers
ctest --preset acoustics-sanitizers
cmake --preset desktop
cmake --build --preset desktop
ctest --preset desktop
cmake --preset desktop-sanitizers
cmake --build --preset desktop-sanitizers
ctest --preset desktop-sanitizers
```

Las pruebas comprueban frecuencias publicadas, condiciones de empotramiento,
ortogonalidad modal, escalas físicas, conservación y disipación de energía,
equilibrio bajo fuerza constante, impulso del pulso, presión y retardo, y WAV.
Si hay Python, una prueba del ejecutable comprueba además CSV y audio juntos:
silencio antes de la llegada, silencio sin excitación, ganancia independiente de
la física y escalas de presión y energía al duplicar el impulso.
También se conservan las pruebas del núcleo rígido y el oráculo Eigen.
Las nuevas pruebas verifican el balance de impulso angular de las reacciones,
la rigidez de uno y dos pares de dientes, modos de la tapa, causalidad, escalas
de presión y energía y evolución en ambos sentidos a 0.1×, 1× y 3×. Con el
dispositivo SDL de prueba se verifican pausa, paso, silencio, audio no nulo,
cambio de escala temporal y reinicio de energía y presión.

## Fuentes

- [Litak y Friswell (2004), *Dynamics of a Gear System with Faults in Meshing
  Stiffness*](https://arxiv.org/abs/nlin/0405053): referencia para el enfoque de
  rigidez variable del engrane; esta implementación omite su modelo de holgura.
- [SDL2, audio encolado](https://wiki.libsdl.org/SDL2/SDL_QueueAudio): API de reproducción;
  el cálculo físico está fuera del controlador del dispositivo.
- [Sharma, Lal y Srivastava (2011), *Free Vibration Analysis of Circular Plate of
  Variable Thickness Resting on Pasternak Foundation*](https://www.iaps.org.in/journal/index.php/journaliaps/article/download/642/517/519):
  tabla 2, caso uniforme sin cimentación, borde empotrado. Los parámetros
  \(\omega a^2\sqrt{\rho h/D}\) de referencia son 10.2158, 39.7711 y 89.1041.
- [Jim Woodhouse, *Plate vibration*](https://euphonics.org/3-2-3-plate-vibration/):
  ecuación de flexión y rigidez de placas delgadas.
- [Jim Woodhouse, *The Rayleigh integral and the baffled piston*](https://euphonics.org/4-3-2-the-rayleigh-integral-and-the-baffled-piston/):
  radiación de una superficie vibrante en una pantalla rígida.
- [van den Doel, Kry y Pai (2001), *FoleyAutomatic*](https://www.cs.ubc.ca/labs/lci/papers/docs2001/van-foleyautomatic.pdf)
  y [Zheng y James (2011), *Toward High-Quality Modal Contact Sound*](https://www.cs.cornell.edu/projects/Sound/mc/ModalContactSound2011.pdf):
  referencias para ampliar el experimento hacia sonido excitado por contacto.

Los libros de Goldstein y Brogliato siguen siendo referencias del núcleo
mecánico; no bastan por sí solos para justificar este modelo de flexión y
radiación sonora.
