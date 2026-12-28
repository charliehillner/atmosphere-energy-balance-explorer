# Atmosphere & Energy Balance Explorer

**Softwarearchitektur** · Lernphase 1: Grundlagen der Atmosphäre  
Version 1.0 · 26.12.2026 · Architektur abgestimmt

Fachliche Referenz: `Atmosphere-Energy-Balance-Explorer-Modellspezifikation.md`.
Dieses Dokument ergänzt die mathematische Spezifikation um die Struktur der Software. Es verändert weder die Modellgleichungen noch den vereinbarten Projektumfang.

## Inhaltsverzeichnis

- [1. Architekturziele](#1-architekturziele)
- [2. Technologie-Stack](#2-technologie-stack)
- [3. Schichten und Abhängigkeiten](#3-schichten-und-abhängigkeiten)
- [4. Projektstruktur](#4-projektstruktur)
- [5. Programmierparadigma und Datenstrukturen](#5-programmierparadigma-und-datenstrukturen)
- [6. Wiederverwendung mathematischer Strukturen](#6-wiederverwendung-mathematischer-strukturen)
- [7. Benutzeroberfläche](#7-benutzeroberfläche)
- [8. Validierung und Tests](#8-validierung-und-tests)
- [9. Bewusste Abgrenzung](#9-bewusste-abgrenzung)
- [10. Implementierungsreihenfolge](#10-implementierungsreihenfolge)
- [11. Zusammenfassung der Architekturentscheidungen](#11-zusammenfassung-der-architekturentscheidungen)

## 1. Architekturziele

**So modular wie nötig, so einfach wie möglich.**

Das Projekt ist eine wissenschaftliche Experimentierumgebung und ein eigenständig umzusetzendes Lernprojekt, kein umfassendes Softwareframework. Die mathematischen und physikalischen Modelle stehen im Mittelpunkt.

- Physikalische Modelle sind unabhängig von der Benutzeroberfläche aufrufbar und testbar (z. B. in Skripten oder Jupyter Notebooks).
- Vier eigenständige Experimente mit eigenen Modellparametern und Modellzuständen. M3 unterteilt sich in drei eigenständige Teilmodule. Keine physikalische Kopplung der Module.
- Wiederverwendung gemeinsamer mathematischer Funktionen, Profile und geeigneter numerischer Verfahren.
- Reproduzierbarkeit: gleiche Eingangsdaten und numerische Einstellungen liefern gleiche Resultate.
- Erweiterbarkeit für spätere Lernphasen, ohne deren Anforderungen vorwegzunehmen.
- Inkrementelle Entwicklung und Validierung, ohne ungenutzte Abstraktionen vorab anzulegen.

## 2. Technologie-Stack

| Technologie | Zweck |
|---|---|
| Python | Modellierung und Anwendung |
| NumPy | Vektorisierte Berechnungen und numerische Datenstrukturen |
| SciPy | Numerische Integration, Differentialgleichungen und Nullstellensuche |
| Streamlit | Interaktive Benutzeroberfläche |
| Plotly | Interaktive wissenschaftliche Diagramme |
| pytest | Automatisierte Tests |
| Git | Versionsverwaltung |
| `pyproject.toml` | Paketkonfiguration und Abhängigkeiten |

Pandas ist bei Bedarf für tabellarische Darstellungen möglich, jedoch keine notwendige Voraussetzung für die Modellschicht. Konkrete Python-Version, Paketversionen und Build-Werkzeuge werden beim Projektsetup festgelegt. Eine Datenbank oder ein separater Server für die Modellberechnung ist nicht erforderlich.

## 3. Schichten und Abhängigkeiten

Die Anwendung ist ein **modularer Monolith** mit einem eigenständigen installierbaren Python-Paket und einer davon getrennten Streamlit-Oberfläche.

```mermaid
flowchart TD
    UI[Presentation Layer: Streamlit und Plotly] --> Models[Physical Model Layer]
    Models --> Numerics[Numerics: Integration, DGL, Nullstellensuche]
    Models --> Common[Common: Konstanten und Profile]
    Tests[Automatisierte Tests] -. prüft .-> Models
    Tests -. prüft .-> Numerics
    Tests -. prüft .-> Common
```

| Komponente | Verantwortlichkeit |
|---|---|
| Presentation Layer (`app/`) | Widgets, Modellwahl, Eingabeumrechnung, Modellaufrufe, Fehlerdarstellung, Visualisierung und Erläuterung der Ergebnisse |
| Physical Model Layer (`atmosphere.models`) | Physikalische Gleichungen, analytische Lösungen, Modellparameter, fachliche Validierung, Ableitung physikalischer Kenngrößen und Modellresultate |
| Numerics (`atmosphere.numerics`) | Wiederverwendbare numerische Verfahren, z. B. Euler-Verfahren und bei Bedarf gemeinsame Schnittstellen zu SciPy |
| Common (`constants.py`, `profiles.py`) | Physikalische Konstanten und wiederverwendbare eindimensionale Profilfunktionen |
| Tests (`tests/`) | Unabhängige Prüfung der Modelle und numerischen Hilfsfunktionen |

**Abhängigkeitsregeln:**

- Die Benutzeroberfläche importiert das wissenschaftliche Paket; das Paket importiert niemals die Benutzeroberfläche, Streamlit oder Plotly.
- Numerische Verfahren kennen die physikalischen Modelle nicht; sie erhalten beispielsweise eine callable rechte Seite einer Differentialgleichung.
- Physikalische Modellmodule können gemeinsame Funktionen anderer Modelle nutzen, solange die Abhängigkeiten gerichtet bleiben und keine zyklischen Imports entstehen.
- Gemeinsame Konstanten und Profile benötigen keine Kenntnis einzelner Experimente.
- Keine gemeinsamen veränderlichen Modellzustände zwischen den Modulen. Wiederverwendung von Code ist nicht mit der Kopplung physikalischer Zustände gleichzusetzen.

## 4. Projektstruktur

Vorgesehen ist ein `src`-Layout, bei dem das Paket `atmosphere` unabhängig von der Anwendung installiert und importiert werden kann.

```text
atmosphere-energy-balance-explorer/
├── pyproject.toml
├── README.md
├── .gitignore
│
├── docs/
│   ├── model-specification.md
│   └── architecture.md
│
├── src/
│   └── atmosphere/
│       ├── __init__.py
│       ├── constants.py
│       ├── profiles.py
│       │
│       ├── models/
│       │   ├── __init__.py
│       │   ├── hydrostatics.py
│       │   ├── moist_air.py
│       │   ├── thermal_radiation.py
│       │   ├── absorption.py
│       │   ├── energy_balance.py
│       │   └── greenhouse.py
│       │
│       └── numerics/
│           ├── __init__.py
│           ├── integration.py
│           ├── ode.py
│           └── roots.py
│
├── app/
│   ├── main.py
│   └── pages/
│       ├── hydrostatics.py
│       ├── moist_atmosphere.py
│       ├── thermal_radiation.py
│       ├── absorption.py
│       ├── energy_balance.py
│       └── greenhouse.py
│
└── tests/
    ├── test_profiles.py
    ├── test_hydrostatics.py
    ├── test_moist_air.py
    ├── test_thermal_radiation.py
    ├── test_absorption.py
    ├── test_energy_balance.py
    ├── test_greenhouse.py
    └── test_numerics.py
```

Die Struktur ist das angestrebte Zielbild, keine Verpflichtung, sämtliche Dateien beim Projektstart anzulegen. Beispielsweise sind `integration.py` und `roots.py` nur dann nötig, wenn tatsächlich wiederverwendbare Hilfsfunktionen entstehen. Die Dateinamen der Dokumente unter `docs/` sind kurze optionale Repository-Namen für die beiden bereits erstellten Spezifikationen.

### Zuordnung der physikalischen Modellmodule

| Lernmodul | Modellmodul | Primäre Verantwortung |
|---|---|---|
| M1 – Hydrostatic Atmosphere | `hydrostatics.py` | Zustandsgleichung, Druck- und Dichteprofile, hydrostatischer Solver, Kenngrößen |
| M2 – Moist Atmosphere | `moist_air.py` | Gemischgaskonstante, virtuelle Temperatur, Feuchteprofile und Wasserdampfsäulenmasse; Wiederverwendung der Hydrostatik |
| M3.1 – Thermal Radiation | `thermal_radiation.py` | Planck-Spektrum, Schwarzkörper und graue Körper, spektrale Integration |
| M3.2 – Radiation & Absorption | `absorption.py` | Optische Dicke, Absorption und Transmission, absorbierende Massendichte |
| M3.3 – Planetary Energy Balance | `energy_balance.py` | Albedomodelle, Strahlungsbilanz, Gleichgewichte, Stabilität, Zeitentwicklung |
| M4 – Greenhouse Effect & Multilayer Atmosphere | `greenhouse.py` | Ein- und Mehrschichtenmodelle, Strahlungsflüsse, stationäre und dynamische Lösungen |

## 5. Programmierparadigma und Datenstrukturen

**Vereinbart ist ein funktional orientierter hybrider Ansatz.** Physikalische Zusammenhänge sollen möglichst unmittelbar als mathematische Funktionen erkennbar bleiben. Klassen werden eingesetzt, wenn sie einen konkreten Mehrwert bieten, insbesondere zur Bündelung von Parametern und zur strukturierten Rückgabe von Ergebnissen.

### 5.1 Reine Funktionen als Standard

Physikalische Funktionen erhalten explizite Argumente und liefern Resultate ohne versteckte Zustandsänderung oder Abhängigkeit von der Benutzeroberfläche.

Beispielhafte Signaturen (keine Implementierungen oder verbindlichen API-Verträge):

```python
def air_density(pressure, temperature): ...
def virtual_temperature(temperature, specific_humidity): ...
def planck_radiance(wavelength, temperature): ...
def optical_depth_integrand(density, absorption_coefficient): ...
```

Vorteile: direkte Entsprechung zur mathematischen Spezifikation, einfache Komposition, isolierte Testbarkeit und Vektorisierbarkeit. Numerische Modellfunktionen dürfen ihrerseits auf analytische Funktionen und geeignete Solver zurückgreifen.

### 5.2 Dataclasses für Parameterbündel

Bei mehreren zusammengehörigen Parametern eines Modells können Dataclasses sinnvoll sein. Parameterobjekte sollten nicht unbemerkt während eines Experiments verändert werden.

```python
from dataclasses import dataclass

@dataclass(frozen=True)
class EnergyBalanceParameters:
    solar_constant: float
    albedo: float
    emissivity: float
    heat_capacity: float
```

Dieses Beispiel betrifft die Variante mit konstanter Albedo. Das konkrete Parameterformat der temperaturabhängigen Albedo wird erst bei Umsetzung von M3.3 definiert. Dataclasses dienen zunächst als Datencontainer, nicht als Basis einer Modellvererbungshierarchie.

### 5.3 Dataclasses für strukturierte Resultate

Mehrere zusammengehörige numerische Ergebnisse können in einem strukturierten Rückgabeobjekt gebündelt werden.

```python
from dataclasses import dataclass
import numpy as np

@dataclass
class HydrostaticResult:
    altitude: np.ndarray
    temperature: np.ndarray
    pressure: np.ndarray
    density: np.ndarray
```

Hier beziehen sich gleich lange eindimensionale Arrays auf das gleiche Höhenraster. Die tatsächliche Temperatur bleibt in M2 von der virtuellen Temperatur unterscheidbar. Bei numerischen Zeitreihen müssen Zeitachse und Zustandsdimension eindeutig dokumentiert sein.

Für triviale Berechnungen genügen gewöhnliche Funktionsargumente und Rückgabewerte. Es wird nicht für jede Funktion eine eigene Parameter- oder Ergebnisklasse benötigt.

### 5.4 Konventionen

- NumPy-Arrays sind die bevorzugte Struktur für numerische Profile, Spektren und Zeitreihen.
- Ausschließlich SI-Einheiten in der mathematischen Modellschicht; erst die Oberfläche wandelt geeignete Ein- und Ausgabeeinheiten um (km, hPa, g/kg, µm, °C, Tage/Jahre).
- Naturkonstanten zentral in `constants.py` hinterlegen, entsprechend der mathematischen Spezifikation.
- Englische Bezeichner in Code und Paketstruktur. Konkrete Funktionssignaturen, Datentypen und Arrayformen werden während der Implementierung festgelegt und dokumentiert.

## 6. Wiederverwendung mathematischer Strukturen

### 6.1 Hydrostatik trockener und feuchter Luft

Für M1 und M2 besitzt das Druck-Anfangswertproblem dieselbe Struktur:

$$
p'(z)=-\frac{g}{R_d\widetilde T(z)}p(z),\qquad p(0)=p_0.
$$

Dabei ist $\widetilde T=T$ für trockene Luft und $\widetilde T=T_v(T,q)$ für feuchte Luft.

```mermaid
flowchart TD
    Dry[M1: Temperaturprofil T] --> Solver[Gemeinsamer hydrostatischer Solver]
    Moist[M2: Temperaturprofil T und Feuchte q] --> Virtual[Virtuelles Temperaturprofil Tv]
    Virtual --> Solver
    Solver --> Result[Druck- und Dichteprofile]
```

M2 benötigt keinen eigenen hydrostatischen Solver. Das Feuchtemodell erzeugt ein virtuelles Temperaturprofil und übergibt dieses an die Hydrostatik aus M1. Die tatsächliche Temperatur wird für die Ergebnisdarstellung gesondert erhalten. Analytische Spezialfälle bleiben fachlich spezifische Funktionen.

### 6.2 Profile als Callables

Verschiedene physikalische Größen werden durch eindimensionale kontinuierliche Funktionen beschrieben.

| Profiltyp | Verwendung |
|---|---|
| Konstant | Temperatur, Feuchte, Dichte |
| Linear | Temperatur |
| Exponentiell abnehmend | Feuchte, Dichte |
| Stückweise linear | Temperatur, Feuchte, Dichte |

Gemeinsame Profilfunktionen bzw. Higher-Order Functions in `profiles.py` können Callables erzeugen, die sich an das jeweilige physikalische Modell übergeben lassen.

```python
# Illustrative Verwendung, keine endgültige API.
temperature_profile = linear_profile(
    intercept=288.15,
    slope=-0.0065,
)

# Temperatur in Kelvin bei 5000 m Höhe:
temperature_profile(5000)

result = solve_hydrostatic(
    altitude=altitude,
    temperature_profile=temperature_profile,
    surface_pressure=101325,
)
```

Generische Profile sind mathematische Funktionen; ihre fachliche Gültigkeit (z. B. positive Temperatur oder Feuchte innerhalb des erlaubten Bereichs) wird im jeweiligen Modellkontext gewährleistet. Stützpunktprofile werden außerhalb ihres Definitionsbereichs nicht extrapoliert. Ein Ausdrucksparser oder eine abstrakte Profilklassenhierarchie ist nicht erforderlich.

### 6.3 Gemeinsame numerische Verfahren für zeitabhängige Modelle

M3.3 und M4 sind Anfangswertprobleme der allgemeinen Form

$$
\dot{\mathbf y}=\mathbf f(t,\mathbf y),\qquad \mathbf y(t_0)=\mathbf y_0.
$$

In M3.3 ist der Zustandsvektor eindimensional, während er im Mehrschichtenmodell von M4 $N+1$ Temperaturkomponenten enthält.

```mermaid
flowchart TD
    EBM[M3.3: Rechte Seite der Energiebilanz] --> IVP[Gemeinsames numerisches Interface]
    Greenhouse[M4: Rechte Seite der Schichtenergiebilanzen] --> IVP
    IVP --> Euler[Explizites Euler-Verfahren]
    IVP --> Adaptive[Adaptiver SciPy-DGL-Solver]
```

Das mathematische Modell definiert die rechte Seite und die zugehörigen Parameter; die numerische Komponente führt die Integration durch. Das explizite Euler-Verfahren wird eigenständig umgesetzt, der adaptive Solver von SciPy genutzt.

Allgemein werden SciPy-Funktionen nur dann durch eigene Schnittstellen gekapselt, wenn dies echten Mehrwert bietet, z. B. ein konsistentes Ergebnisformat für mehrere Verfahren oder tatsächlich geteilte Validierungslogik. Eine Bibliotheksfunktion darf direkt vom Modell aufgerufen werden, wenn eine eigene Abstraktion unnötig ist.

Auswertungsgitter und Integrationsschrittweite sind unabhängig zu behandeln. Dies gilt insbesondere bei adaptiver Zeitintegration.

### 6.4 Weitere gemeinsame Funktionen

- Numerische Integration für Hydrostatik, Säulenmassen, spektrale Integration und optische Dicke.
- Physikalische Strahlungsfunktionen für M3.1, M3.3 und M4, sofern sie tatsächlich denselben Zusammenhang beschreiben.
- Nullstellensuche für Gleichgewichte und gegebenenfalls Schwellenwerte (z. B. Druckhalbierung oder 50 % Absorption).

Wiederverwendbare Abstraktionen werden erst bei konkretem Bedarf extrahiert; keine hypothetischen Anforderungen späterer Lernphasen vorwegnehmen.

## 7. Benutzeroberfläche

Die Streamlit-Anwendung stellt die sechs experimentellen Seiten bereit (M1, M2, M3.1, M3.2, M3.3, M4). Die Navigation darf die drei M3-Seiten als gemeinsames fachliches Modul gruppieren.

Jede Seite folgt demselben grundlegenden Ablauf:

1. Modellvariante und Parameter auswählen.
2. Benutzerwerte in SI-Einheiten umrechnen und an die Modellschicht übergeben.
3. Analytische und/oder numerische Resultate aus den Modellfunktionen entgegennehmen.
4. Ergebnisse und abgeleitete Kenngrößen visualisieren.
5. Modellannahmen, Modellgrenzen und auftretende Fehler verständlich darstellen.

Diagramme werden in der Präsentationsschicht mit Plotly erstellt. Die Modellschicht liefert numerische Daten, keine fertigen Plotly-Figuren. Eine Seite darf eigene lokale Widget- und Darstellungszustände besitzen, jedoch keine versteckten gemeinsamen Atmosphärenzustände mit anderen Seiten.

Konkrete UI-Layouts werden während der Umsetzung anhand der mathematischen Modellspezifikation entwickelt. Eine komplexe Zustandsverwaltung oder frühzeitige Optimierung von Berechnungszeiten ist nicht Teil dieser Architektur.

## 8. Validierung und Tests

| Ebene | Verantwortung | Beispiele |
|---|---|---|
| Eingabevalidierung | Modellschicht (auch ohne UI), UI unterstützt Eingabe | Gültige Parameterbereiche, positive Temperaturen, monotone Stützpunkte, kompatible Arrayformen |
| Numerische Validierung | Modelle/Numerik | Solver erfolgreich, endliche Resultate, geeignete Schrittweiten, kein Verschweigen nicht erreichter Schwellenwerte |
| Wissenschaftliche Validierung | pytest und Modellauswertung | Analytische Referenzlösungen, Energieerhaltung, Zustandsgleichungen, physikalische Grenzfälle |

Fehler werden explizit angezeigt, nicht durch stillschweigendes Clipping oder falsche Ersatzwerte verdeckt. Gut definierte mathematische Grenzfälle (z. B. transparente Atmosphäre, keine Schichten) werden entsprechend der fachlichen Spezifikation berücksichtigt. Numerische Gleichheiten werden mit geeigneten absoluten und relativen Toleranzen geprüft.

### Teststrategie

- Tests werden **parallel zur Implementierung** der jeweils betroffenen Modellfunktionen entwickelt.
- Testdateien orientieren sich an der fachlichen Modulstruktur; die mathematische Modellspezifikation enthält die konkreten wissenschaftlichen Testfälle.
- Die wichtigsten Tests laufen ohne Start der Streamlit-Oberfläche.
- Neben isolierten Funktionstests prüfen wir modulübergreifende mathematische Äquivalenzen (z. B. M2 bei trockener Luft reproduziert M1; M4 mit $N=0$ reproduziert das passende Modell aus M3.3).
- Numerische Verfahren werden gegen analytische Lösungen und unabhängige physikalische Identitäten validiert.
- Interaktive Seiten werden ergänzend manuell auf Eingaben, Darstellungen und verständliche Fehlermeldungen geprüft.

## 9. Bewusste Abgrenzung

Folgende Komponenten sind für dieses Lernprojekt nicht erforderlich:

- Datenbank und Experimentpersistierung
- Separates Backend oder REST-API
- Repository-Pattern und zusätzliche Service-Schicht
- Dependency-Injection-Framework
- Klassenhierarchie mit abstrakten Modellbasisklassen
- Separates JavaScript-Frontend neben Streamlit
- Docker als verpflichtender Bestandteil
- Komplexe Zustandsverwaltung und gemeinsame physikalische Zustände der Module
- Allgemeines meteorologisches Framework für alle zukünftigen Lernphasen

Die fachlichen Ausschlüsse ergeben sich weiterhin unverändert aus der mathematischen Modellspezifikation.

## 10. Implementierungsreihenfolge

Die Umsetzung erfolgt inkrementell in der bereits vereinbarten Modulreihenfolge:

1. Minimales Projektsetup (Paketstruktur, Abhängigkeiten, Git, pytest).
2. M1 – Hydrostatic Atmosphere; nur die für M1 benötigten gemeinsamen Komponenten anlegen.
3. M2 – Moist Atmosphere; hydrostatische Funktionen wiederverwenden.
4. M3.1 – Thermal Radiation.
5. M3.2 – Radiation & Absorption.
6. M3.3 – Planetary Energy Balance; gemeinsamen zeitabhängigen numerischen Solver bei Bedarf entwickeln.
7. M4 – Greenhouse Effect & Multilayer Atmosphere; vorhandene numerische Strukturen wiederverwenden.
8. Gesamtvalidierung, wissenschaftliche Experimente und Abschlussdokumentation.

Für jedes Modul bietet sich folgender Arbeitszyklus an: Modellfunktionen schreiben → mathematisch-physikalische Tests erstellen → interaktive Seite ergänzen → Ergebnisse interpretieren. Die Implementierung wird vom Lernenden eigenständig vorgenommen; diese Architektur dient als Referenz, nicht als vollständiger Implementierungsentwurf.

## 11. Zusammenfassung der Architekturentscheidungen

| Entscheidung | Festlegung |
|---|---|
| Architektur | Schlanker modularer Monolith |
| Projektstruktur | Installierbares Python-Paket im `src`-Layout, separate Streamlit-Anwendung |
| Paradigma | Funktional orientierter hybrider Ansatz |
| Klassen | Dataclasses für sinnvolle Parameterbündel und strukturierte Resultate |
| Physikalische Funktionen | Reine Funktionen, explizite Eingaben und Ausgaben |
| Profile | Callables, bei Bedarf erzeugt durch Higher-Order Functions |
| Numerische Daten | Bevorzugt NumPy-Arrays |
| Numerische Verfahren | SciPy und selbst implementiertes explizites Euler-Verfahren |
| Visualisierung | Streamlit und Plotly |
| Validierung | Eingabevalidierung, numerische Validierung, wissenschaftliche Tests |
| Tests | pytest, parallel zur Implementierung |
| Modulabhängigkeiten | Gerichtete Wiederverwendung von Code, keine gemeinsamen Modellzustände |
| Erweiterbarkeit | Fachliche Modellbibliothek für spätere Nutzung geeignet; keine spekulativen Abstraktionen |

Die konkrete Implementierung, Paketversionen und detaillierten APIs bleiben bewusst offen. Sie werden bei der Umsetzung der einzelnen Module entschieden.
