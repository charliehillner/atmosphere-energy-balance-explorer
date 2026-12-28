# Atmosphere & Energy Balance Explorer

**Mathematische Modellspezifikation** · Lernphase 1: Grundlagen der Atmosphäre  
Version 1.0 · 26.12.2026 · Fachlicher Umfang abgestimmt

## Inhaltsverzeichnis

- [0. Projektübergreifende Festlegungen](#0-projektübergreifende-festlegungen)
- [1. M1 – Hydrostatic Atmosphere](#1-m1--hydrostatic-atmosphere)
- [2. M2 – Moist Atmosphere](#2-m2--moist-atmosphere)
- [3. M3 – Radiation & Planetary Energy Balance](#3-m3--radiation--planetary-energy-balance)
  - [3.1 Thermal Radiation](#31-thermal-radiation)
  - [3.2 Radiation & Absorption](#32-radiation--absorption)
  - [3.3 Planetary Energy Balance](#33-planetary-energy-balance)
- [4. M4 – Greenhouse Effect & Multilayer Atmosphere](#4-m4--greenhouse-effect--multilayer-atmosphere)
- [5. Gesamtumfang und Abgrenzung](#5-gesamtumfang-und-abgrenzung)

## 0. Projektübergreifende Festlegungen

### 0.1 Ziel und Vorgehen

Interaktive wissenschaftliche Experimentierumgebung für idealisierte Modelle der Atmosphäre und ihres Energiehaushalts. Das Ziel ist physikalisches Verständnis, nicht die möglichst realitätsgetreue Simulation der Erde oder eine Wettervorhersage.

Die vier Module sind **eigenständige Experimente** mit separaten Modellparametern und Zuständen. Gemeinsame mathematische Funktionen und Solver dürfen wiederverwendet werden; eine physikalische Kopplung der Module ist nicht Teil dieses Projekts. Die Implementierung erfolgt eigenständig in Python mit Streamlit als Oberfläche. Die Softwarearchitektur wird separat spezifiziert.

- Beschränkung auf die in Lernphase 1 behandelte Physik. Numerische und mathematische Ergänzungen dienen ausschließlich deren Vertiefung.
- Modellfunktionen unabhängig von der Oberfläche nutzbar und testbar.
- Analytische Referenzlösungen, physikalische Erhaltungssätze und Grenzfälle als Validierungsgrundlage.
- Reproduzierbare deterministische Ergebnisse, dokumentierte Annahmen und Wertebereiche.
- Ausschließlich SI-Einheiten in der Modellschicht; geeignete Umrechnung für die Darstellung (z. B. km, hPa, °C, g/kg, µm, Tage/Jahre).
- Vorgeschlagene Standardwerte sind veränderbare Modellparameter, keine empirische Kalibrierung.

### 0.2 Gemeinsame Konstanten

| Symbol | Bedeutung | Wert | SI-Einheit |
|---|---|---:|---|
| $g$ | Erdbeschleunigung | 9,80665 | m/s² |
| $R_d$ | Spezifische Gaskonstante trockener Luft | 287,05 | J/(kg K) |
| $R_v$ | Spezifische Gaskonstante von Wasserdampf | 461,5 | J/(kg K) |
| $h$ | Planck-Konstante | $6{,}62607015\times10^{-34}$ | J s |
| $c$ | Lichtgeschwindigkeit im Vakuum | 299792458 | m/s |
| $k_B$ | Boltzmann-Konstante | $1{,}380649\times10^{-23}$ | J/K |
| $\sigma$ | Stefan-Boltzmann-Konstante | $5{,}670374419\times10^{-8}$ | W/(m² K⁴) |
| $b$ | Wiensche Verschiebungskonstante (Wellenlängendarstellung) | $2{,}897771955\times10^{-3}$ | m K |

### 0.3 Allgemeine numerische Anforderungen

Parameter und Stützpunkte müssen endlich und im jeweiligen zulässigen Bereich liegen. Temperaturangaben erfolgen als absolute Temperaturen in Kelvin. Numerische Gleichheiten werden mit geeigneten absoluten und relativen Toleranzen geprüft. Solverfehler, nichtphysikalische Resultate sowie nicht erreichte Gleichgewichte oder Schwellenwerte werden kenntlich gemacht; sie werden nicht stillschweigend korrigiert. Auswertungsraster und Integrationsschrittweite sind zu unterscheiden.

---

## 1. M1 – Hydrostatic Atmosphere

**Leitfrage:** Wie bestimmen die Temperaturverteilung und der Bodendruck die vertikalen Druck- und Dichteprofile?

### 1.1 Modellannahmen

- Eindimensionale vertikale, trockene Atmosphäre im hydrostatischen Gleichgewicht.
- Ideale Gasgleichung und konstante Erdbeschleunigung.
- Vorgegebenes stetiges Temperaturprofil $T(z)>0$ auf $[0,z_{\max}]$; keine Energiebilanz zur Bestimmung von $T$.

### 1.2 Modellgleichungen

$$
\frac{dp}{dz}=-\rho g,\qquad p=\rho R_dT.
$$

Das Druckprofil folgt aus dem Anfangswertproblem

$$
\boxed{p'(z)=-\frac{g}{R_d T(z)}p(z),\quad p(0)=p_0.}
$$

Dichte und allgemeine Integrallösung:

$$
\rho(z)=\frac{p(z)}{R_dT(z)},\qquad
p(z)=p_0\exp\left(-\frac{g}{R_d}\int_0^z\frac{ds}{T(s)}\right).
$$

### 1.3 Temperaturprofile und analytische Referenzlösungen

**A – Isotherme Atmosphäre:** $T(z)=T_0$.

$$
p(z)=p_0e^{-z/H_p},\qquad H_p=\frac{R_dT_0}{g}.
$$

**B – Lineares Temperaturprofil:** $T(z)=T_0-\Gamma z$ (positive $\Gamma$ bedeutet Abkühlung mit der Höhe). Für $\Gamma\ne0$:

$$
p(z)=p_0\left(1-\frac{\Gamma z}{T_0}\right)^{g/(R_d\Gamma)}.
$$

Der Grenzfall $\Gamma=0$ wird durch Modell A behandelt. Bei $\Gamma>0$ muss $T_0-\Gamma z_{\max}>0$ gelten.

**C – Benutzerdefiniertes Profil:** Stützpunkte $(z_i,T_i)$ mit stückweise linearer Interpolation:

$$
T(z)=T_i+\frac{T_{i+1}-T_i}{z_{i+1}-z_i}(z-z_i),\quad z\in[z_i,z_{i+1}].
$$

Bedingungen: mindestens zwei Stützpunkte, $z_0=0$, streng steigende Höhen, positive Temperaturen, letzter Stützpunkt $z_{\max}$. Keine Extrapolation. Temperaturinversionen und isotherme Abschnitte sind möglich. Eine beliebige Python-Temperaturfunktion darf intern unterstützt werden; die Oberfläche bietet vordefinierte Modelle und Stützpunkte, keinen Ausdrucksparser.

### 1.4 Eingabeparameter

| Parameter | Bedeutung | SI-Einheit | Standardvorschlag |
|---|---|---|---:|
| $p_0$ | Bodendruck, $>0$ | Pa | 101325 |
| $T_0$ | Bodentemperatur, $>0$ | K | 288,15 |
| $g$ | Erdbeschleunigung, $>0$ | m/s² | 9,80665 |
| $R_d$ | Gaskonstante, $>0$ | J/(kg K) | 287,05 |
| $\Gamma$ | Temperaturabnahmerate | K/m | 0,0065 |
| $z_{\max}$ | Maximale Modellhöhe, $>0$ | m | 10000 |
| $(z_i,T_i)$ | Stützpunkte bei Modell C | m, K | – |

### 1.5 Lösungsverfahren

1. Direkte analytische Lösung für isotherme und lineare Profile.
2. Numerische Integration von $1/T(z)$ und anschließende Exponentialabbildung.
3. Direkte numerische Lösung des Druck-Anfangswertproblems (z. B. `scipy.integrate.solve_ivp`).

Optional: exakte Lösung für das stückweise lineare Profil durch Verkettung der analytischen Intervalllösungen mit dem Druck am jeweils linken Stützpunkt als Anfangswert. Die drei Verfahren sollen vergleichbar sein, soweit sie auf das gewählte Profil anwendbar sind.

### 1.6 Ergebnisse und Visualisierungen

- Vertikale Profile von $T(z)$, $p(z)$ und $\rho(z)$ mit Höhe auf der vertikalen Achse.
- Vergleich analytischer und numerischer Lösungen, einschließlich Abweichungen.
- Lokale Druckskalenhöhe $H_p(z)=R_dT(z)/g$.
- Höhe mit $p(z)=p_0/2$, falls im Modellbereich erreicht (isotherm: $H_p\ln 2$).
- Druckgradient $p'=-\rho g$ und Dichtegradient auf differenzierbaren Teilintervallen:

$$
\rho'=-\rho\left(\frac{g}{R_dT}+\frac{T'}{T}\right).
$$

- Atmosphärische Säulenmasse bis zur Modellobergrenze:

$$
M(z)=\int_0^z\rho(s)\,ds=\frac{p_0-p(z)}{g}.
$$

Der Anteil der modellierten Säulenmasse unterhalb $z$ ist $M(z)/M(z_{\max})$; dies ist nicht automatisch der Anteil an der gesamten realen Atmosphäre.

### 1.7 Validierung

| Test | Erwartung |
|---|---|
| Anfangsbedingung | $p(0)=p_0$ |
| Positivität | $p,T,\rho>0$ |
| Druckmonotonie | $p'<0$ |
| Zustandsgleichung | $p=\rho R_dT$ |
| Grenzfall | Lineares Profil konvergiert für $\Gamma\to0$ gegen die isotherme Lösung |
| Numerische Genauigkeit | Übereinstimmung mit analytischen Referenzen |
| Stützpunktübergänge | $T,p,\rho$ stetig |
| Hydrostatische Konsistenz | $g\int_0^{z_{\max}}\rho(z)dz=p_0-p(z_{\max})$ (numerisch unabhängig prüfen) |

### 1.8 Wissenschaftliche Experimente

- Einfluss von Bodentemperatur und Temperaturabnahmerate auf Druck und Dichte.
- Muss Dichte mit der Höhe abnehmen? Welche Rolle spielt der Temperaturgradient?
- Auswirkungen von Inversionen und isothermen Schichten.
- Anteil der Säulenmasse unterhalb einer bestimmten Höhe.
- Vergleich der numerischen Lösungsverfahren und ihrer Genauigkeit.

---

## 2. M2 – Moist Atmosphere

**Leitfrage:** Wie beeinflusst Wasserdampf die vertikale Druck- und Dichteverteilung?

### 2.1 Annahmen

Wie M1, jedoch ideales Gasgemisch aus trockener Luft und Wasserdampf mit unabhängig vorgegebenem Temperatur- und spezifischem Feuchteprofil. **Sättigung wird bewusst ignoriert**; auch übersättigte Zustände sind mathematisch zulässig. Keine Kondensation, Verdunstung, Wolkenbildung oder latente Wärme.

### 2.2 Modellgleichungen

Spezifische Feuchte (Massenanteil des Wasserdampfs):

$$
q=\frac{m_v}{m_d+m_v},\quad 0\le q\le1.
$$

Für atmosphärische Experimente werden wesentlich kleinere Werte verwendet. Die Gaskonstante des Gemischs und die virtuelle Temperatur lauten

$$
R_m(q)=(1-q)R_d+qR_v,\qquad
\boxed{T_v=T\left[1+q\left(\frac{R_v}{R_d}-1\right)\right].}
$$

$$
p=\rho R_m(q)T=\rho R_dT_v.
$$

Damit:

$$
\boxed{p'(z)=-\frac{g}{R_dT_v(z)}p(z),\quad p(0)=p_0,}
$$

$$
p(z)=p_0\exp\left(-\frac{g}{R_d}\int_0^z\frac{ds}{T_v(s)}\right),\quad
\rho(z)=\frac{p(z)}{R_dT_v(z)}.
$$

Der hydrostatische Solver aus M1 kann über die Substitution $T\mapsto T_v$ wiederverwendet werden. Die tatsächliche Temperatur $T$ bleibt von $T_v$ begrifflich getrennt.

### 2.3 Feuchteprofile

| Modell | Definition |
|---|---|
| Trocken | $q(z)=0$ |
| Konstant | $q(z)=q_0$ |
| Exponentiell | $q(z)=q_0e^{-z/H_q}$ |
| Benutzerdefiniert | Stückweise lineare Interpolation der Stützpunkte $(z_i,q_i)$ |

Die exponentielle Abnahme ist eine idealisierte Parametrisierung, keine aus den Modellgleichungen abgeleitete Gesetzmäßigkeit. Stützpunkte müssen das Modellintervall abdecken, streng steigende Höhen und gültige Feuchtewerte besitzen; keine Extrapolation. Alle Temperaturprofile aus M1 stehen zur Verfügung.

### 2.4 Eingabeparameter

Zusätzlich zu M1:

| Parameter | Bedeutung | SI-Einheit | Standardvorschlag |
|---|---|---|---:|
| $R_v$ | Gaskonstante von Wasserdampf | J/(kg K) | 461,5 |
| $q_0$ | Spezifische Feuchte am Boden | kg/kg | 0,01 |
| $H_q$ | Feuchteskalenhöhe, $>0$ | m | 2000 |
| $(z_i,q_i)$ | Feuchtestützpunkte | m, kg/kg | – |

Anzeige der Feuchte vorzugsweise in g/kg (intern kg/kg).

### 2.5 Lösungsverfahren und analytische Spezialfälle

Numerische Integration und direkter DGL-Solver werden aus M1 übernommen.

**A – Konstante Temperatur und Feuchte:** konstantes $T_v$, daher $p(z)=p_0e^{-gz/(R_dT_v)}$ und $H_p=R_dT_v/g$.

**B – Lineare Temperatur und konstante Feuchte:** mit $\beta=1+q_0(R_v/R_d-1)$ gilt $T_v(z)=\beta(T_0-\Gamma z)$. Die analytische Referenz aus M1 ist mit $T_0\mapsto\beta T_0$ und $\Gamma\mapsto\beta\Gamma$ anwendbar. Für $\Gamma\ne0$:

$$
p(z)=p_0\left(1-\frac{\Gamma z}{T_0}\right)^{g/(R_d\beta\Gamma)}.
$$

**C – Konstante Temperatur und exponentielle Feuchte:** mit $a=q_0(R_v/R_d-1)$ gilt $T_v(z)=T_0(1+ae^{-z/H_q})$. Das Integral

$$
\int_0^z\frac{ds}{1+ae^{-s/H_q}}
$$

besitzt eine analytische Lösung. Deren Herleitung bleibt bewusst eine Aufgabe für die eigenständige Implementierung; sie kann als zusätzliche Referenzlösung genutzt werden.

### 2.6 Ausgaben und Visualisierungen

Vergleich der feuchten Atmosphäre ($m$) mit einer trockenen Referenz ($d$) bei identischem Bodendruck und tatsächlichem Temperaturprofil:

- $p_m,p_d$ und $\rho_m,\rho_d$ über der Höhe.
- $T,T_v$ und virtuelle Temperaturkorrektur $T_v-T$.
- Feuchteprofil $q(z)$.
- Relative Druck- und Dichteabweichungen:

$$
\Delta_p(z)=\frac{p_m(z)-p_d(z)}{p_d(z)},\qquad
\Delta_\rho(z)=\frac{\rho_m(z)-\rho_d(z)}{\rho_d(z)}.
$$

- Wasserdampfmasse je Flächeneinheit (niederschlagbares Wasser innerhalb des Modellintervalls):

$$
\boxed{W=\int_0^{z_{\max}}q(z)\rho(z)\,dz.}
$$

Einheit kg/m²; 1 kg/m² entspricht näherungsweise 1 mm flüssigem Wasser. Dies ist eine hypothetische vollständige Kondensation und kein Niederschlagsmodell.

### 2.7 Validierung

Alle anwendbaren Tests aus M1 plus:

| Test | Erwartung |
|---|---|
| Trockener Grenzfall | $q=0$ reproduziert M1 |
| Virtuelle Temperatur | $T_v\ge T$ |
| Zustandsgleichung | $p=\rho R_dT_v=\rho R_mT$ |
| Dichte bei gleichem $p,T$ | Für $q>0$ geringere Dichte als trockene Luft |
| Druck bei gleichem $p_0,T(z)$ | $p_m(z)\ge p_d(z)$ |
| Analytische Spezialfälle | Numerische Lösung stimmt mit Referenzen überein |
| Wasserdampfsäulenmasse | $W\ge0$, bei $q=0$ ist $W=0$ |
| Konstante Feuchte | $W=q_0[p_0-p(z_{\max})]/g$ |

### 2.8 Wissenschaftliche Experimente

- Einfluss realistischer Wasserdampfmengen und Bodentemperaturen auf das Druckprofil.
- Bedeutung der vertikalen Feuchteverteilung gegenüber der Gesamtmenge.
- Ist bei gleichem Bodendruck feuchte Luft in jeder Höhe weniger dicht? (Lokale Zustandsgleichung und unterschiedliche Druckprofile konkurrieren.)
- Wasserdampfmasse in verschiedenen Höhenschichten.

---

## 3. M3 – Radiation & Planetary Energy Balance

Drei fachlich aufeinander aufbauende, unabhängig ausführbare Teile.

### 3.1 Thermal Radiation

#### 3.1.1 Annahmen und Modellgleichungen

Schwarze und graue Körper im thermischen Gleichgewicht; isotrope Strahldichte, keine spektralen Emissionslinien und keine wellenlängenabhängige Emissivität.

Plancksches Strahlungsgesetz in Wellenlängendarstellung:

$$
B_\lambda(T)=\frac{2hc^2}{\lambda^5}\frac{1}{\exp(hc/(\lambda k_BT))-1}.
$$

$B_\lambda$ ist die spektrale Strahldichte in W m⁻² sr⁻¹ m⁻¹. Die spektrale Ausstrahlung in die gesamte Hemisphäre ist

$$
M_\lambda(T,\varepsilon)=\varepsilon\pi B_\lambda(T),
$$

in W m⁻² m⁻¹, mit $\varepsilon=1$ für den schwarzen Körper und konstanter $\varepsilon\in[0,1]$ für den grauen Körper.

Analytische Referenzen:

$$
\lambda_{\mathrm{peak}}=\frac{b}{T},\qquad
\int_0^\infty M_\lambda(T,\varepsilon)\,d\lambda=\varepsilon\sigma T^4.
$$

Die Peak-Wellenlänge ist bei $\varepsilon=0$ für das identisch verschwindende Emissionsspektrum nicht eindeutig bestimmt. Für ein Wellenlängenband $[\lambda_1,\lambda_2]$:

$$
P_{[\lambda_1,\lambda_2]}=\int_{\lambda_1}^{\lambda_2}M_\lambda(T,\varepsilon)\,d\lambda,
$$

$$
F_{[\lambda_1,\lambda_2]}=\frac{P_{[\lambda_1,\lambda_2]}}{\varepsilon\sigma T^4}\quad (\varepsilon>0).
$$

Der relative Anteil ist für graue Körper mit positiver konstanter Emissivität derselbe wie für schwarze Körper. Für $\varepsilon=0$ ist der Anteil nicht definiert.

#### 3.1.2 Eingabeparameter und Verfahren

| Parameter | Bedeutung | SI-Einheit | Beispiel |
|---|---|---|---|
| $T$ | Temperatur, $>0$ | K | Sonne: 5778; Erde: 288 |
| $\varepsilon$ | Emissivität | – | 1 |
| $\lambda_{\min},\lambda_{\max}$ | Positives Wellenlängenintervall | m | – |
| $n$ | Anzahl Auswertungspunkte | – | – |
| $\lambda_1,\lambda_2$ | Positives Integrationsintervall | m | Sichtbar: 0,38–0,75 µm (Anzeigeeinheit) |

Numerische Auswertung des Spektrums, numerische Maximierung und Integration. Bei großen Exponenten auf numerische Stabilität achten; endliche Integrationsintervalle enthalten nicht zwangsläufig die gesamte emittierte Strahlung. Die numerische Gesamtintegration muss daher ein ausreichend großes Intervall bzw. eine geeignete Transformation verwenden.

#### 3.1.3 Ergebnisse und Visualisierungen

- Vergleich solarer und terrestrischer Spektren, absolut und auf das jeweilige Maximum normiert (nur für nichtverschwindende Spektren).
- Wellenlänge des Maximums, Gesamtausstrahlung, Ausstrahlung und Anteil in ausgewähltem Spektralband.
- Wellenlänge vorzugsweise in µm; logarithmische Achse für große Wellenlängenbereiche sinnvoll. Bei Umrechnung in W/(m² µm) ist der Faktor $10^{-6}$ gegenüber W/(m² m) zu berücksichtigen.
- Spektren beziehen sich auf die jeweiligen Körperoberflächen, ohne geometrische Verdünnung oder atmosphärische Absorption. Normierte Spektren sind nicht für den Vergleich absoluter Intensitäten geeignet.

#### 3.1.4 Validierung und Experimente

| Test | Erwartung |
|---|---|
| Positivität | $B_\lambda(T)>0$ für $T,\lambda>0$ (numerisch ggf. Unterlauf) |
| Temperaturmonotonie | $B_\lambda$ steigt bei festem $\lambda$ mit $T$ |
| Numerische Maximierung | Peak entspricht dem Wienschen Gesetz |
| Numerische Integration | Gesamtausstrahlung entspricht Stefan-Boltzmann |
| Verdopplung von $T$ | 16-fache Gesamtausstrahlung, halbierte Peak-Wellenlänge (bei positiver Emissivität) |
| Spektrale Anteile | $F\in[0,1]$ |
| Grauer Körper | Spektrum und Gesamtleistung skalieren linear mit $\varepsilon$ |

Experimente: spektrale Trennung von solarer und terrestrischer Strahlung; sichtbarer Anteil der Sonnenstrahlung; Einfluss von Temperatur und Emissivität; Fehler durch begrenzte Integrationsintervalle und Rasterauflösung.

### 3.2 Radiation & Absorption

#### 3.2.1 Annahmen

Eindimensionaler Strahlungstransport entlang einer vorgegebenen Strecke $s\in[0,s_{\max}]$; nur Absorption, keine Streuung oder Eigenemission. Dichte und ggf. Feuchte sind vorgegeben. Ein einzelnes Strahlungsband mit konstantem Massenabsorptionskoeffizienten $k\ge0$; keine realen spektralen Absorptionsdaten erforderlich.

#### 3.2.2 Modellgleichungen

Sei $\rho_a(s)$ die absorbierende Massendichte. Für die bandintegrierte Intensität, hier als Strahlungsfluss je Flächeneinheit entlang des gewählten Weges modelliert:

$$
I'(s)=-k\rho_a(s)I(s),\qquad I(0)=I_0.
$$

$$
\boxed{\tau(s)=k\int_0^s\rho_a(u)\,du,\quad I(s)=I_0e^{-\tau(s)}.}
$$

$$
\mathcal T(s)=e^{-\tau(s)},\quad a(s)=1-e^{-\tau(s)},\quad \mathcal T+a=1.
$$

Absorbierter Strahlungsfluss: $I_0-I(s)$. Lokale Absorption pro Weglänge: $-I'(s)=k\rho_a(s)I(s)$. Die optische Dicke ist dimensionslos und analog zur kumulativen Hazardfunktion; $\mathcal T$ entspricht der Survivalfunktion.

**A – Gesamtes Medium:** $\rho_a=\rho$; $k$ wird auf die gesamte Massendichte bezogen.

**B – Nur Wasserdampf absorbiert:** $\rho_a=q\rho$; $k=k_v$ wird auf die Wasserdampfmasse bezogen.

$$
\tau(s)=k_v\int_0^s q(u)\rho(u)\,du.
$$

Bei einem vertikalen Weg über das gesamte Modellintervall gilt folglich $\tau=k_vW$ (vgl. M2). Profile aus M1/M2 dürfen als Funktionen wiederverwendet werden, ohne gemeinsame Zustände der Module vorauszusetzen.

#### 3.2.3 Dichteprofile und Referenzlösungen

Die folgenden analytischen Lösungen gelten für Absorption durch das gesamte Medium (Variante A):

| Profil | $\rho(s)$ | $\tau(s)$ |
|---|---|---|
| Homogen | $\rho_0$ | $k\rho_0s$ |
| Exponentiell | $\rho_0e^{-s/H_\rho}$ | $k\rho_0H_\rho(1-e^{-s/H_\rho})$ |
| Benutzerdefiniert | Stückweise linear zwischen Stützpunkten | Numerische Integration bzw. DGL |

Beim exponentiellen Profil gilt $\tau(\infty)=k\rho_0H_\rho$: Trotz unendlicher Weglänge ist die optische Dicke endlich. Bei Variante B wird zusätzlich eines der Feuchteprofile aus M2 verwendet; die numerischen Verfahren gelten unverändert für $\rho_a$. Stützpunkte müssen das Wegintervall abdecken und streng steigende Positionen sowie nichtnegative Dichten besitzen.

#### 3.2.4 Eingabeparameter und Verfahren

| Parameter | Bedeutung | SI-Einheit |
|---|---|---|
| $I_0\ge0$ | Anfangsstrahlungsfluss | W/m² |
| $k\ge0$ | Massenabsorptionskoeffizient | m²/kg |
| $\rho_0\ge0$ | Anfangsdichte | kg/m³ |
| $H_\rho>0$ | Dichteskalenhöhe | m |
| $s_{\max}>0$ | Maximale Weglänge | m |
| $(s_i,\rho_i)$ | Dichtestützpunkte | m, kg/m³ |
| Feuchteparameter | Nur Variante B, siehe M2 | kg/kg, m |

Analytische Lösungen für einfache Profile, direkte numerische Integration von $k\rho_a$ sowie numerische Lösung der Intensitäts-DGL.

#### 3.2.5 Ergebnisse und Visualisierungen

- Dichteprofil (ggf. zusätzlich Feuchte und absorbierende Massendichte), optische Dicke, Transmission, Absorption und Intensität als Funktionen der Weglänge.
- Gesamte optische Dicke, transmittierter und absorbierter Anteil sowie absorbierte Strahlungsleistung pro Fläche.
- Weglänge bis zur 50-prozentigen Absorption ($\tau=\ln2$), sofern im endlichen Modellbereich erreichbar.
- Lokale absorbierte Energie je Weglänge zur Untersuchung der räumlichen Verteilung.

#### 3.2.6 Validierung und Experimente

| Test | Erwartung |
|---|---|
| Transparentes Medium / Vakuum | $k=0$ oder $\rho_a=0\Rightarrow\tau=0,\ I=I_0$ |
| Anfangsbedingung | $I(0)=I_0$, $\tau(0)=0$ |
| Monotonie | $\tau$ fällt nicht; $I$ steigt nicht |
| Bilanz | $\mathcal T+a=1$ |
| Optisch dünn | $a\approx\tau$ für $\tau\ll1$ |
| Optisch dick | $a\to1$ für $\tau\to\infty$ |
| Numerische Referenz | Übereinstimmung mit den analytischen Lösungen |
| Nur Wasserdampf | $q=0\Rightarrow\tau=0$ |

Experimente: Verdopplung von Dichte oder Absorptionskoeffizient; abnehmender zusätzlicher Absorptionseffekt bei größerer optischer Dicke; Transmission trotz unendlicher Weglänge; gleiche Säulenmasse mit unterschiedlicher räumlicher Dichteverteilung; Einfluss der Wasserdampfsäulenmasse.

### 3.3 Planetary Energy Balance

#### 3.3.1 Annahmen

Nulldimensionales Energiebilanzmodell (0D-EBM): kugelförmiger Planet mit räumlich homogener Temperatur $T(t)$ und konstanter solarer Einstrahlung. Effektive, konstante flächenbezogene Wärmekapazität; thermische Ausstrahlung nach Stefan-Boltzmann. Keine explizite Atmosphäre. Albedo entweder konstant oder temperaturabhängig. Emissivität konstant (schwarzer oder grauer Körper).

#### 3.3.2 Modellgleichungen

$$
Q_{\mathrm{in}}(T)=\frac{(1-\alpha(T))S_0}{4},\qquad
Q_{\mathrm{out}}(T)=\varepsilon\sigma T^4.
$$

$$
\boxed{c_A\dot T=Q_{\mathrm{in}}(T)-Q_{\mathrm{out}}(T),\quad T(0)=T_{\mathrm{init}}.}
$$

Der Faktor $1/4$ folgt aus dem Verhältnis von bestrahlter Querschnittsfläche zu Kugeloberfläche. Sei $f(T)=(Q_{\mathrm{in}}-Q_{\mathrm{out}})/c_A$.

#### 3.3.3 Eingabeparameter

| Parameter | Bedeutung | SI-Einheit | Standardvorschlag |
|---|---|---|---:|
| $S_0>0$ | Solarkonstante | W/m² | 1361 |
| $\alpha$ | Planetare Albedo (konstant oder Funktion) | – | 0,3 (konstant) |
| $0<\varepsilon\le1$ | Emissivität | – | 1 |
| $c_A>0$ | Effektive flächenbezogene Wärmekapazität | J/(m² K) | $10^8$ |
| $T_{\mathrm{init}}>0$ | Anfangstemperatur | K | 288,15 |
| $t_{\max}>0$ | Simulationsdauer | s | 100 Jahre, in s umrechnen |

Die Wärmekapazität ist eine idealisierte Größe. Für reguläre positive Gleichgewichte wird $0\le\alpha<1$ vorausgesetzt. Insbesondere wäre bei $\varepsilon=0$ und positiver absorbierter Leistung kein stationäres Gleichgewicht vorhanden; dieser singuläre Fall ist hier nicht erforderlich.

#### 3.3.4 Modell A – Konstante Albedo

$$
\boxed{T^*=\left(\frac{(1-\alpha)S_0}{4\varepsilon\sigma}\right)^{1/4}.}
$$

$$
f'(T)=-\frac{4\varepsilon\sigma T^3}{c_A}<0\qquad (T>0).
$$

Das positive Gleichgewicht ist asymptotisch stabil. Für kleine Störungen um das Gleichgewicht gilt die linearisierte Näherung

$$
T(t)-T^*\approx(T_{\mathrm{init}}-T^*)e^{-t/\tau_T},\qquad
\boxed{\tau_T=\frac{c_A}{4\varepsilon\sigma(T^*)^3}.}
$$

Die Wärmekapazität beeinflusst die Dynamik, aber nicht die Gleichgewichtstemperatur.

#### 3.3.5 Modell B – Temperaturabhängige Albedo

Die Eis-Albedo-Rückkopplung wird durch eine logistische Albedofunktion modelliert:

$$
\boxed{\alpha(T)=\alpha_{\mathrm{warm}}+\frac{\alpha_{\mathrm{kalt}}-\alpha_{\mathrm{warm}}}{1+\exp((T-T_c)/w)}.}
$$

| Parameter | Bedeutung | Standardvorschlag |
|---|---|---:|
| $\alpha_{\mathrm{kalt}}$ | Albedo einer vereisten Erde | 0,6 |
| $\alpha_{\mathrm{warm}}$ | Albedo einer warmen Erde | 0,3 |
| $T_c$ | Mittelpunkt des Übergangs | 263,15 K |
| $w$ | Übergangsskala | 5 K |

Bedingungen: $0\le\alpha_{\mathrm{warm}}\le\alpha_{\mathrm{kalt}}<1$, $T_c>0$, $w>0$. Die Funktion ist rein idealisiert und keine empirisch geschätzte Albedofunktion.

Gleichgewichte sind Lösungen der Gleichung

$$
F(T)=\frac{(1-\alpha(T))S_0}{4}-\varepsilon\sigma T^4=0.
$$

Es können mehrere Gleichgewichte existieren. Ihre lokale Stabilität ergibt sich aus

$$
f'(T)=-\frac{1}{c_A}\left(\frac{S_0}{4}\alpha'(T)+4\varepsilon\sigma T^3\right).
$$

Insbesondere gilt mit $x=(T-T_c)/w$

$$
\alpha'(T)=-\frac{\alpha_{\mathrm{kalt}}-\alpha_{\mathrm{warm}}}{w}\frac{e^x}{(1+e^x)^2}.
$$

Die stabilisierende Planck-Rückkopplung (höhere Ausstrahlung bei Erwärmung) konkurriert mit der destabilisierenden Eis-Albedo-Rückkopplung (höhere Absorption bei Erwärmung).

| Bedingung | Klassifikation |
|---|---|
| $f'(T^*)<0$ | Asymptotisch stabil |
| $f'(T^*)>0$ | Instabil |
| $f'(T^*)=0$ | Linearisierung nicht entscheidend |

Für ein gegebenes positives Suchintervall sollen die numerisch auffindbaren Gleichgewichte bestimmt und klassifiziert werden. Eine reine Vorzeichenwechselsuche kann tangentiale Nullstellen übersehen; diese Einschränkung gegebenenfalls dokumentieren. Eine vollständige Bifurkationsanalyse ist nicht gefordert.

#### 3.3.6 Numerische Verfahren

- Explizites Euler-Verfahren mit wählbarer Schrittweite $\Delta t$:

$$
T_{j+1}=T_j+\Delta t\,f(T_j).
$$

- Adaptiver DGL-Solver (z. B. `scipy.integrate.solve_ivp`).
- Numerische Gleichgewichtssuche und Vergleich mit der analytischen Lösung bei konstanter Albedo.
- Vergleich mehrerer Starttemperaturen bei ansonsten identischen Parametern.

Die physikalische Stabilität eines Gleichgewichts ist von numerischer Stabilität zu unterscheiden. Bei Euler ist nahe eines stabilen Gleichgewichts $|1+\Delta t f'(T^*)|<1$ die lineare Stabilitätsbedingung. Nichtpositive Temperaturen infolge zu großer Schrittweiten sind kein gültiges physikalisches Ergebnis.

#### 3.3.7 Ergebnisse und Visualisierungen

- Strahlungsbilanz als Funktion der Temperatur: $Q_{\mathrm{in}}(T)$ und $Q_{\mathrm{out}}(T)$ mit Schnittpunkten.
- Bei temperaturabhängiger Albedo: Darstellung der Albedofunktion.
- Phasendiagramm $f(T)$ mit Nullstellen und Kennzeichnung ihrer Stabilität.
- Temperaturentwicklung $T(t)$ für eine oder mehrere Anfangstemperaturen sowie Vergleich der numerischen Verfahren.
- Gleichgewichtstemperaturen, Stabilitätsklassifikationen, Strahlungsflüsse und für konstante Albedo Relaxationszeit.

**Abgestimmter Basisscope:** Beide Albedomodelle sind enthalten. Keine automatisierten Parametersweeps, Bifurkationsdiagramme oder Hystereseexperimente.

#### 3.3.8 Validierung

| Test | Erwartung |
|---|---|
| Stationäre Lösung | Numerische Nullstelle stimmt mit analytischem $T^*$ überein (konstante Albedo) |
| Stationäre Initialisierung | $T(0)=T^*\Rightarrow T(t)=T^*$ |
| Wärmekapazität | Veränderung der Dynamik, nicht der Gleichgewichte |
| Albedogrenzen | $0\le\alpha(T)\le1$ |
| Konstante Albedo | Modell B reproduziert A bei $\alpha_{\mathrm{kalt}}=\alpha_{\mathrm{warm}}$ |
| Linearisierung | Kleine Störungen um das stabile Gleichgewicht folgen näherungsweise exponentieller Relaxation |
| Energieerhaltung | Integrierter Nettoenergiefluss entspricht der Änderung der gespeicherten Energie |
| Numerische Konvergenz | Euler nähert sich bei abnehmender Schrittweite der Referenzlösung |

Energieerhaltung (numerische Integration unabhängig von der berechneten Temperaturänderung prüfen):

$$
\boxed{c_A[T(t)-T_{\mathrm{init}}]=\int_0^t[Q_{\mathrm{in}}(T(s))-Q_{\mathrm{out}}(T(s))]\,ds.}
$$

#### 3.3.9 Wissenschaftliche Experimente

- Sensitivität der Gleichgewichtstemperatur gegenüber Albedo und Solarkonstante.
- Einfluss der Wärmekapazität auf die Relaxation.
- Konkurrenz von Planck- und Eis-Albedo-Rückkopplung.
- Existenz stabiler und instabiler Gleichgewichte und unterschiedliche Langzeittemperaturen bei identischen äußeren Bedingungen, aber unterschiedlichen Anfangswerten.
- Vergleich physikalischer und numerischer Stabilität anhand unterschiedlicher Euler-Schrittweiten.

---

## 4. M4 – Greenhouse Effect & Multilayer Atmosphere

**Leitfrage:** Wie kann eine kurzwellendurchlässige, langwellenabsorbierende Atmosphäre die Oberflächentemperatur verändern, und wie stellt sich das Strahlungsgleichgewicht dynamisch ein?

### 4.1 Gemeinsame Annahmen

- $N$ horizontal homogene atmosphärische Schichten mit je einer homogenen Temperatur; die Schichten besitzen keine festgelegte geometrische Höhe.
- Atmosphäre vollständig transparent für kurzwellige Sonnenstrahlung. Planetare Albedo konstant; die Oberfläche absorbiert den nicht reflektierten Anteil.
- Oberfläche schwarz im langwelligen Bereich. Atmosphärische Schichten absorbieren und emittieren langwellige Strahlung; Emission nach Stefan-Boltzmann in beide Richtungen.
- Kein langwelliger Reflexionsanteil: nicht absorbierte Strahlung wird transmittiert.
- Konstante positive flächenbezogene Wärmekapazitäten $C_i$.
- Kein konvektiver, latenter oder leitender Wärmetransport. Keine Kopplung an hydrostatische Modelle.

Gemeinsame Größen:

$$
Q=\frac{(1-\alpha)S_0}{4},\qquad T_e=\left(\frac{Q}{\sigma}\right)^{1/4}.
$$

$T_e$ bezeichnet die effektive Strahlungstemperatur im Gleichgewicht (und die Oberflächentemperatur der schwarzen, atmosphärenlosen Referenz).

### 4.2 Modell A – Einschichtmodell mit variabler Emissivität

#### 4.2.1 Energiebilanz und Strahlungsflüsse

$T_0$: Temperatur der Oberfläche, $T_1$: Temperatur der Atmosphäre. Die atmosphärische Absorptivität gleich der Emissivität $\varepsilon\in[0,1]$ im betrachteten langwelligen Strahlungsband (Kirchhoff).

| Strahlungsfluss | Leistung pro Fläche |
|---|---|
| Absorbierte Solarstrahlung an der Oberfläche | $Q$ |
| Gesamte langwellige Emission der Oberfläche | $\sigma T_0^4$ |
| Von der Atmosphäre absorbierter Anteil | $\varepsilon\sigma T_0^4$ |
| Direkt von der Oberfläche ins Weltall transmittierter Anteil | $(1-\varepsilon)\sigma T_0^4$ |
| Atmosphärische Gegenstrahlung zur Oberfläche | $\varepsilon\sigma T_1^4$ |
| Atmosphärische Emission ins Weltall | $\varepsilon\sigma T_1^4$ |

$$
\boxed{C_0\dot T_0=Q-\sigma T_0^4+\varepsilon\sigma T_1^4,}
$$

$$
\boxed{C_1\dot T_1=\varepsilon\sigma T_0^4-2\varepsilon\sigma T_1^4.}
$$

Anfangsbedingungen: $T_i(0)=T_{i,\mathrm{init}}$ für $i=0,1$.

#### 4.2.2 Stationäre Lösung

Für $\varepsilon>0$:

$$
T_1^*=\frac{T_0^*}{2^{1/4}},\qquad
\boxed{T_0^*=\left(\frac{Q}{\sigma(1-\varepsilon/2)}\right)^{1/4}=\frac{T_e}{(1-\varepsilon/2)^{1/4}}.}
$$

Modellierter Treibhauseffekt: $\Delta T=T_0^*-T_e$.

**Grenzfall $\varepsilon=0$:** Die Atmosphäre ist vollständig energetisch entkoppelt und behält ihre Anfangstemperatur. Es gibt keine eindeutig bestimmte atmosphärische Gleichgewichtstemperatur; $T_0^*=T_e$. Bei $\varepsilon=1$ ergibt sich das vollständig absorbierende Einschichtmodell.

#### 4.2.3 Gesamtenergiebilanz

Ausstrahlung ins Weltall (OLR):

$$
\mathrm{OLR}=(1-\varepsilon)\sigma T_0^4+\varepsilon\sigma T_1^4.
$$

$$
\frac{d}{dt}(C_0T_0+C_1T_1)=Q-\mathrm{OLR}.
$$

Im Gleichgewicht gilt $\mathrm{OLR}=Q$.

### 4.3 Modell B – N-Schichten-Modell mit vollständiger Absorption

#### 4.3.1 Energiebilanz und Strahlungsflüsse

Alle atmosphärischen Schichten sind im langwelligen Band schwarz ($\varepsilon_i=1$). Index $i=0$ bezeichnet die Erdoberfläche, $i=1,\ldots,N$ die atmosphärischen Schichten von unten nach oben. Langwelliger Strahlungsaustausch findet nur zwischen unmittelbar benachbarten Schichten bzw. zwischen oberster Schicht und Weltall statt.

Aufwärts gerichtete Nettostrahlungsflüsse an den Grenzflächen:

$$
F_i=\sigma(T_i^4-T_{i+1}^4),\qquad i=0,\ldots,N-1,
$$

$$
F_N=\sigma T_N^4.
$$

Für $N\ge1$ erhalten wir:

$$
\boxed{C_0\dot T_0=Q-\sigma(T_0^4-T_1^4),}
$$

$$
\boxed{C_i\dot T_i=\sigma(T_{i-1}^4-2T_i^4+T_{i+1}^4),\quad i=1,\ldots,N-1,}
$$

$$
\boxed{C_N\dot T_N=\sigma(T_{N-1}^4-2T_N^4).}
$$

Mit $T_i(0)=T_{i,\mathrm{init}}$. Äquivalent: $C_0\dot T_0=Q-F_0$, $C_i\dot T_i=F_{i-1}-F_i$ für $i\ge1$.

**Grenzfall $N=0$:** Nur die Oberfläche, $C_0\dot T_0=Q-\sigma T_0^4$. Damit ist auch die Flussformulierung ohne atmosphärische Schicht anwendbar.

#### 4.3.2 Stationäre Lösung

An jeder Grenzfläche beträgt der stationäre Nettostrahlungsfluss $Q$. Beginnend bei $\sigma(T_N^*)^4=Q$ ergibt Rekursion nach unten:

$$
\boxed{T_i^*=\left(\frac{(N+1-i)Q}{\sigma}\right)^{1/4},\quad i=0,\ldots,N.}
$$

Insbesondere:

$$
T_N^*=T_e,\qquad T_0^*=(N+1)^{1/4}T_e,
$$

$$
\Delta T=T_0^*-T_e=\big[(N+1)^{1/4}-1\big]T_e.
$$

Eine immer größere Zahl vollständig absorbierender Schichten führt in diesem Modell zu unrealistisch hohen Oberflächentemperaturen; dies ist eine Folge seiner Idealannahmen, keine Aussage über reale geometrische Schichtdicken oder eine Verfeinerung eines physikalisch gleichbleibenden Modells.

#### 4.3.3 Gesamtenergiebilanz

Durch Summation der Schichtgleichungen heben sich die internen Strahlungsflüsse teleskopisch auf:

$$
\boxed{\frac{d}{dt}\sum_{i=0}^N C_iT_i=Q-\sigma T_N^4.}
$$

Für beide Modelle lässt sich die integrierte Energieerhaltung schreiben als

$$
\boxed{\sum_{i=0}^N C_i[T_i(t)-T_i(0)]=\int_0^t[Q-\mathrm{OLR}(s)]\,ds,}
$$

mit den jeweiligen OLR-Definitionen (Modell A: $N=1$). Im stationären Zustand entspricht die OLR genau $Q$.

### 4.4 Eingabeparameter

| Parameter | Bedeutung | SI-Einheit / Bereich |
|---|---|---|
| $S_0$ | Solarkonstante | W/m², $>0$ |
| $\alpha$ | Konstante planetare Albedo | $0\le\alpha<1$ |
| $\varepsilon$ | Atmosphärische Emissivität (Modell A) | $[0,1]$ |
| $N$ | Anzahl atmosphärischer Schichten (Modell B) | $N\in\mathbb{N}_0$ |
| $C_0$ | Wärmekapazität der Oberfläche | J/(m² K), $>0$ |
| $C_i$ | Wärmekapazität der Schicht $i$ | J/(m² K), $>0$ |
| $T_{i,\mathrm{init}}$ | Anfangstemperatur der Schicht $i$ bzw. Oberfläche | K, $>0$ |
| $t_{\max}$ | Simulationsdauer | s, $>0$ |
| $\Delta t$ | Euler-Schrittweite | s, $>0$ |

Für $S_0$ und $\alpha$ gelten die Standardvorschläge aus M3.3. Die Oberfläche besitzt ihren eigenen Wärmekapazitätsparameter; für alle atmosphärischen Schichten wird in der Oberfläche standardmäßig eine gemeinsame Wärmekapazität angeboten. Die Modellschicht unterstützt individuelle $C_i$. Konkrete Standardwerte für $C_i$, Starttemperaturen und Simulationsdauer werden bei der Umsetzung festgelegt.

### 4.5 Numerische Verfahren

Vektorwertiges Anfangswertproblem:

$$
\dot{\mathbf T}=\mathbf f(\mathbf T),\qquad \mathbf T(0)=\mathbf T_{\mathrm{init}}.
$$

Die Dimension ist $N+1$. Explizites Euler-Verfahren und adaptiver DGL-Solver (`scipy.integrate.solve_ivp`) wie in M3.3. Gleichgewichtstemperaturen werden analytisch bestimmt und mit numerischen Langzeitsimulationen verglichen; eine hinreichend lange Simulationszeit ist dabei erforderlich. Keine automatisierte Eigenwertanalyse der Jacobi-Matrix. Stabilität wird mittels gezielter Störungen und numerischer Trajektorien untersucht.

### 4.6 Ergebnisse und Visualisierungen

- Temperaturentwicklung $T_i(t)$ aller Schichten mit analytischen Gleichgewichtstemperaturen als Referenz.
- Stationäres Temperaturprofil über dem Schichtindex, ausdrücklich nicht über geometrischer Höhe.
- Strahlungsflüsse an Grenzflächen; in Modell A direkte Transmission und atmosphärische Gegenstrahlung getrennt darstellen.
- Planetare Nettostrahlungsbilanz $Q-\mathrm{OLR}(t)$ und Vergleich von Ein- und Ausstrahlung.
- Oberflächentemperatur und $\Delta T$ in Abhängigkeit von Emissivität (A) oder Schichtanzahl (B). Die analytische stationäre Formel genügt; kein automatisierter dynamischer Parametersweep erforderlich.

### 4.7 Validierung und Testfälle

| Test | Erwartung |
|---|---|
| Keine Atmosphäre | B mit $N=0$ entspricht M3.3 bei konstanter Albedo und schwarzer Oberfläche |
| Transparente Atmosphäre | A mit $\varepsilon=0$ reproduziert die atmosphärenlose Oberflächendynamik; $T_1$ bleibt konstant |
| Volle Absorption | A mit $\varepsilon=1$ entspricht B mit $N=1$, bei gleichen Wärmekapazitäten und Anfangswerten |
| Stationäre Initialisierung | Temperaturen bleiben konstant |
| Stationäre Referenz | Numerische Langzeitlösung nähert sich analytischem Gleichgewicht (bei gekoppeltem System und ausreichender Dauer) |
| Wärmekapazitäten | Beeinflussen Dynamik, nicht das eindeutig bestimmte stationäre Gleichgewicht |
| Strahlungsbilanz | Im Gleichgewicht $\mathrm{OLR}=Q$; bei B sämtliche $F_i=Q$ |
| Energieerhaltung | Summe der Schichtenergiebilanzen ergibt $Q-\mathrm{OLR}$; integrierte Bilanz ist erfüllt |

### 4.8 Wissenschaftliche Experimente

- Einfluss der atmosphärischen Emissivität auf die Oberflächentemperatur.
- Warum bleibt $T_e$ unverändert, obwohl sich die Oberfläche erwärmt?
- Zeitliche Reaktion der Schichten auf eine plötzliche Erhöhung der Oberflächentemperatur (geänderte Anfangsbedingung).
- Einfluss verschiedener Wärmekapazitäten auf die Annäherung ans Gleichgewicht.
- Temperaturentwicklung bei zunehmender Anzahl vollständig absorbierender Schichten und Ursachen unrealistisch hoher Temperaturen.
- Physikalische Modellgrenzen und Abweichung von der realen Atmosphäre.

---

## 5. Gesamtumfang und Abgrenzung

| Modul | Vereinbarter Funktionsumfang |
|---|---|
| M1 | Isotherme, lineare und benutzerdefinierte stückweise lineare Temperaturprofile; analytische und numerische Hydrostatik |
| M2 | Feuchteprofile, virtuelle Temperatur, Wiederverwendung des hydrostatischen Solvers, Vergleich trocken/feucht, Wasserdampfsäulenmasse |
| M3.1 | Schwarze und graue Körper, Emissionsspektren, Wien- und Stefan-Boltzmann-Gesetz, spektrale Integration |
| M3.2 | Absorption durch das gesamte Medium oder allein durch Wasserdampf, Dichteprofile, optische Dicke, Transmission |
| M3.3 | Konstante und temperaturabhängige Albedo, zeitliche Simulation, Gleichgewichte und lokale Stabilität, mehrere Anfangstemperaturen; nur Basisscope |
| M4 | Einschichtmodell mit variabler Emissivität, N-Schichten-Modell mit vollständiger Absorption, stationäre und dynamische Lösungen, Energieerhaltung |

**Bewusst ausgeschlossen:** Ausdrucksparser; physikalische Kopplung der Module; Sättigungsprüfung und Kondensation; Wolken, latente Wärme, Konvektion und Strömungen; spektral aufgelöster Strahlungstransport mit realen Absorptionsspektren; automatisierte Parametersweeps, Bifurkationsdiagramme und Hystereseexperimente in M3.3; allgemeines Mehrschichtenmodell mit individuellen Emissivitäten; automatisierte Eigenwert-Stabilitätsanalyse in M4; verpflichtende reale Messdaten und Wettervorhersage.

**Optional:** Exakte stückweise analytische Drucklösung in M1 als zusätzliche Referenz. Die Herleitung des analytisch integrierbaren Feuchtespezialfalls in M2 bleibt Teil der eigenen mathematischen Arbeit.

Diese Datei ist die fachlich-mathematische Referenz für die anschließende Softwarearchitektur und inkrementelle Implementierung. Sie definiert keine konkreten Python-Klassen, Paketstrukturen oder UI-Layouts.
