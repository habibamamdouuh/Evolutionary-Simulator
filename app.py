"""Simple desktop interface for the team's evolutionary simulator."""
import customtkinter as ctk
from tkinter import filedialog, messagebox
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from population_simulator.simulator import simulate_fixed, simulate_demes
from population_simulator.population.wright_fisher import get_allele_status
import math
ctk.set_appearance_mode("dark")

BG = "#181225"
PANEL = "#261C38"
INPUT = "#352749"
PURPLE = "#8B5CF6"
HOVER = "#7C3AED"
BORDER = "#594175"
TEXT = "#F3E8FF"
LAVENDER = "#C4B5FD"

PLOT_COLORS = [
    "#A78BFA",
    "#F472B6",
    "#C084FC",
    "#818CF8",
    "#67E8F9",
    "#E879F9",
    "#FBBF24"
]

class App(ctk.CTk):
    def __init__(self):
        super().__init__()

        self.title("Evolutionary Simulator")
        self.geometry("1200x800")
        self.minsize(1000, 750)
        self.configure(fg_color=BG)

        self.grid_columnconfigure(1, weight=1)
        self.grid_rowconfigure(1, weight=1)

        # Application header
        header = ctk.CTkFrame(self, fg_color="transparent")
        header.grid(
            row=0, column=0, columnspan=2,
            sticky="ew", pady=(20, 10)
        )

        ctk.CTkLabel(
            header,
            text="Evolutionary Simulator",
            font=("Segoe UI", 32, "bold"),
            text_color=TEXT
        ).pack()

        ctk.CTkLabel(
            header,
            text="Explore how populations evolve across generations",
            font=("Segoe UI", 14),
            text_color=LAVENDER
        ).pack(pady=(0, 10))

        # Left panel
        self.tabs = ctk.CTkTabview(
            self,
            width=380,
            fg_color=PANEL,
            corner_radius=18,
            segmented_button_fg_color=INPUT,
            segmented_button_selected_color=PURPLE,
            segmented_button_selected_hover_color=HOVER,
            segmented_button_unselected_color=INPUT,
            segmented_button_unselected_hover_color=BORDER,
            text_color=TEXT
        )

        self.tabs.grid(
            row=1, column=0,
            padx=(20, 10), pady=(0, 20),
            sticky="nsew"
        )

        fixed_tab = self.tabs.add("Fixed population")
        demes_tab = self.tabs.add("Demography")

        fixed = ctk.CTkScrollableFrame(
            fixed_tab,
            fg_color="transparent",
            scrollbar_button_color=BORDER,
            scrollbar_button_hover_color=PURPLE
        )
        fixed.pack(fill="both", expand=True)

        demes = ctk.CTkScrollableFrame(
            demes_tab,
            fg_color="transparent",
            scrollbar_button_color=BORDER,
            scrollbar_button_hover_color=PURPLE
        )
        demes.pack(fill="both", expand=True)

        # Fixed population inputs
        ctk.CTkLabel(
            fixed,
            text="Simulation parameters",
            font=("Segoe UI", 19, "bold"),
            text_color=TEXT
        ).pack(pady=(15, 10))

        self.fixed = self.fields(fixed, [
            ("Population size", "100"),
            ("Initial frequency", "0.5"),
            ("Generations", "200"),
            ("Replicates", "5"),
            ("Seed", "42")
        ])

        ctk.CTkButton(
            fixed,
            text="Run simulation",
            command=self.run,
            fg_color=PURPLE,
            hover_color=HOVER,
            text_color="white",
            font=("Segoe UI", 15, "bold"),
            height=45,
            corner_radius=12
        ).pack(fill="x", padx=10, pady=20)

        # Demography inputs
        ctk.CTkLabel(
            demes,
            text="Demography settings",
            font=("Segoe UI", 19, "bold"),
            text_color=TEXT
        ).pack(pady=10)

        self.path = ctk.CTkEntry(
            demes,
            placeholder_text="Select Demes YAML file",
            fg_color=INPUT,
            border_color=BORDER,
            text_color=TEXT,
            height=35,
            corner_radius=10
        )

        self.path.pack(fill="x", padx=10, pady=5)

        ctk.CTkButton(
            demes,
            text="Browse YAML",
            command=self.browse,
            fg_color=BORDER,
            hover_color=PURPLE,
            corner_radius=10,
            height=32
        ).pack(pady=5)

        self.dem = self.fields(demes, [
            ("Start time ago (blank = auto)", ""),
            ("Replicates", "3"),
            ("Seed", "42")
        ])

        ctk.CTkLabel(
            demes,
            text="Allele configuration",
            font=("Segoe UI", 16, "bold"),
            text_color=TEXT
        ).pack(pady=(8, 2))

        ctk.CTkLabel(
            demes,
            text=(
                "Allele, population, forward generation, count,\n"
                "selection, mutation to allele, mutation to wild type"
            ),
            font=("Segoe UI", 11),
            text_color=LAVENDER,
            wraplength=330
        ).pack()

        self.intros = ctk.CTkTextbox(
            demes,
            height=90,
            fg_color=INPUT,
            text_color=TEXT,
            border_width=1,
            border_color=BORDER,
            corner_radius=10
        )

        self.intros.pack(fill="x", padx=10, pady=5)

        ctk.CTkLabel(
            demes,
            text="One allele per line. Generation 0 is the oldest.",
            font=("Segoe UI", 11),
            text_color=LAVENDER
        ).pack()

        ctk.CTkButton(
            demes,
            text="Run simulation",
            command=self.run,
            fg_color=PURPLE,
            hover_color=HOVER,
            font=("Segoe UI", 15, "bold"),
            height=40,
            corner_radius=12
        ).pack(fill="x", padx=10, pady=10)

        # Right panel
        right = ctk.CTkFrame(
            self,
            fg_color=PANEL,
            corner_radius=18
        )

        right.grid(
            row=1, column=1,
            sticky="nsew",
            padx=(10, 20), pady=(0, 20)
        )

        ctk.CTkLabel(
            right,
            text="Simulation results",
            font=("Segoe UI", 23, "bold"),
            text_color=TEXT
        ).pack(anchor="w", padx=20, pady=(20, 5))

        # Population and allele dropdowns
        controls = ctk.CTkFrame(
            right,
            fg_color="transparent"
        )

        controls.pack(fill="x", padx=15, pady=10)

        ctk.CTkLabel(
            controls,
            text="Population:",
            text_color=LAVENDER
        ).pack(side="left", padx=5)

        self.population = ctk.CTkOptionMenu(
            controls,
            values=["pop1"],
            command=self.refresh,
            fg_color=BORDER,
            button_color=PURPLE,
            button_hover_color=HOVER,
            dropdown_fg_color=INPUT,
            dropdown_hover_color=BORDER,
            text_color=TEXT,
            corner_radius=10
        )

        self.population.pack(side="left", padx=5)

        ctk.CTkLabel(
            controls,
            text="Allele:",
            text_color=LAVENDER
        ).pack(side="left", padx=(15, 5))

        self.allele = ctk.CTkOptionMenu(
            controls,
            values=["A"],
            command=self.draw,
            fg_color=BORDER,
            button_color=PURPLE,
            button_hover_color=HOVER,
            dropdown_fg_color=INPUT,
            dropdown_hover_color=BORDER,
            text_color=TEXT,
            corner_radius=10
        )

        self.allele.pack(side="left", padx=5)

        # Plot type selector
        ctk.CTkLabel(
            controls,
            text="View:",
            text_color=LAVENDER
        ).pack(side="left", padx=(15, 5))

        self.plot_mode = ctk.CTkOptionMenu(
            controls,
            values=["Allele frequency"],
            command=self.draw,
            fg_color=BORDER,
            button_color=PURPLE,
            button_hover_color=HOVER,
            dropdown_fg_color=INPUT,
            dropdown_hover_color=BORDER,
            text_color=TEXT,
            corner_radius=10
        )

        self.plot_mode.pack(side="left", padx=5)

        # Matplotlib figure
        self.figure = Figure(
            figsize=(6, 4),
            dpi=100,
            facecolor=PANEL
        )

        ax = self.figure.add_subplot(111)
        ax.set_facecolor(BG)

        ax.text(
            0.5, 0.5,
            "Run a simulation to view your results",
            color=LAVENDER,
            fontsize=12,
            ha="center",
            va="center",
            transform=ax.transAxes
        )

        ax.set_axis_off()
        self.figure.tight_layout()

        self.canvas = FigureCanvasTkAgg(
            self.figure, master=right
        )

        self.canvas.get_tk_widget().pack(
            fill="both", expand=True,
            padx=15, pady=5
        )

        self.canvas.draw()

        # Numerical results
        self.output = ctk.CTkTextbox(
            right,
            height=135,
            fg_color=INPUT,
            text_color=TEXT,
            corner_radius=12,
            font=("Segoe UI", 14),
            border_width=1,
            border_color=BORDER
        )

        self.output.pack(
            fill="x", padx=20, pady=(10, 20)
        )

        self.output.insert(
            "end",
            "Your simulation summary will appear here."
        )
        

        self.results = []
  
  

    def fields(self, parent, fields):
        entries = {}

        for label, default in fields:

            ctk.CTkLabel(
                parent,
                text=label,
                font=("Segoe UI", 13, "bold"),
                text_color=LAVENDER
            ).pack(anchor="w", padx=10, pady=(5, 2))

            entry = ctk.CTkEntry(
                parent,
                fg_color=INPUT,
                border_color=BORDER,
                border_width=1,
                text_color=TEXT,
                font=("Segoe UI", 14),
                height=35,
                corner_radius=10
            )

            entry.insert(0, default)

            entry.pack(
                fill="x",
                padx=10,
                pady=(0, 5)
            )

            entries[label] = entry

        return entries

    def browse(self):
        path = filedialog.askopenfilename(filetypes=[('YAML files', '*.yaml *.yml'), ('All files', '*.*')])
        if path:
            self.path.delete(0, 'end')
            self.path.insert(0, path)

    def run(self):
        try:
            if self.tabs.get() == 'Fixed population':
                v = {k: e.get() for k,e in self.fixed.items()}
                results = simulate_fixed(int(v['Population size']), float(v['Initial frequency']),
                    int(v['Generations']), int(v['Replicates']), int(v['Seed']) if v['Seed'] else None)
            else:
                v = {k: e.get() for k,e in self.dem.items()}
                introductions, selection, mutation = [], {}, {}
                for line in self.intros.get('1.0', 'end').splitlines():
                    if not line.strip():
                        continue
                    a, pop, g, count, s, forward, backward = [x.strip() for x in line.split(',')]
                    introductions.append((a, pop, int(g), int(count)))
                    selection[a] = float(s)
                    mutation.setdefault('wild_type', {})[a] = float(forward)
                    mutation[a] = {'wild_type': float(backward)}
                start = v['Start time ago (blank = auto)']
                results = simulate_demes(self.path.get(), int(start) if start else None,
                    int(v['Replicates']), int(v['Seed']) if v['Seed'] else None,
                    introductions, mutation, selection)
            self.results = results

            populations = list(results[0]['frequency_history'])

            self.population.configure(values=populations)
            self.population.set(populations[0])

            if self.tabs.get() == "Demography":

                self.plot_mode.configure(
                    values=["Population size", "Allele frequency"]
                )

                if not introductions:
                    self.plot_mode.set("Population size")
                else:
                    self.plot_mode.set("Allele frequency")

            else:
                self.plot_mode.configure(
                    values=["Allele frequency"]
                )
                self.plot_mode.set("Allele frequency")

            self.refresh()
        except Exception as error:
            messagebox.showerror('Simulation error', str(error))

    def refresh(self, _=None):
        if not self.results:
            return
        alleles = list(self.results[0]['frequency_history'][self.population.get()])
        self.allele.configure(values=alleles)
        self.allele.set('A' if 'A' in alleles else alleles[0])
        self.draw()

    
    def draw(self, _=None):
        if not self.results:
            return

        pop = self.population.get()
        mode = self.plot_mode.get()

        self.figure.clear()
        ax = self.figure.add_subplot(111)
        ax.set_facecolor(BG)

        # =====================================
        # POPULATION SIZE GRAPH
        # =====================================
        if mode == "Population size":

            final_sizes = []

            for i, result in enumerate(self.results):

                values = result["population_size_history"][pop]

                ax.plot(
                    values,
                    label=f"Replicate {result['replicate']}",
                    color=PLOT_COLORS[i % len(PLOT_COLORS)],
                    linewidth=2
                )

                valid = [
                    value for value in values
                    if not math.isnan(value)
                ]

                if valid:
                    final_sizes.append(valid[-1])

            ax.set(
                title=f"Population size: {pop}",
                xlabel="Forward generation",
                ylabel="Number of individuals"
            )

            if final_sizes:
                self.output.delete("1.0", "end")

                average = sum(final_sizes) / len(final_sizes)

                self.output.insert(
                    "end",
                    f"Population: {pop}\n"
                    f"Replicates: {len(final_sizes)}\n"
                    f"Average final population size: {average:.2f}\n"
                    f"Minimum final size: {min(final_sizes)}\n"
                    f"Maximum final size: {max(final_sizes)}"
                )

        # =====================================
        # ALLELE FREQUENCY GRAPH
        # =====================================
        else:

            allele = self.allele.get()

            summary = {
                "fixed": 0,
                "lost": 0,
                "polymorphic": 0
            }

            last_generation = None

            for i, result in enumerate(self.results):

                values = result["frequency_history"][pop][allele]

                valid = [
                    (g, p)
                    for g, p in enumerate(values)
                    if not math.isnan(p)
                ]

                marker = (
                    "o" if len(valid) == 1 else None
                )

                ax.plot(
                    values,
                    label=f"Replicate {result['replicate']}",
                    color=PLOT_COLORS[i % len(PLOT_COLORS)],
                    linewidth=2,
                    marker=marker
                )

                if valid:
                    last_generation, final_p = valid[-1]
                    summary[get_allele_status(final_p)] += 1

            ax.set(
                title=f"{allele} in {pop}",
                xlabel="Forward generation",
                ylabel="Allele frequency",
                ylim=(-0.02, 1.02)
            )

            self.output.delete("1.0", "end")

            self.output.insert(
                "end",
                f"Last generation where population exists: {last_generation}\n"
                + "\n".join(
                    f"{key.capitalize()}: {value}"
                    for key, value in summary.items()
                )
            )

        # =====================================
        # COMMON GRAPH STYLING
        # =====================================

        ax.title.set_color(TEXT)
        ax.xaxis.label.set_color(LAVENDER)
        ax.yaxis.label.set_color(LAVENDER)

        ax.tick_params(colors=LAVENDER)

        for spine in ax.spines.values():
            spine.set_color(BORDER)

        ax.grid(
            color=BORDER,
            linestyle="--",
            alpha=0.35
        )

        if len(self.results) <= 10:
            ax.legend(
                facecolor=PANEL,
                edgecolor=BORDER,
                labelcolor=TEXT
            )

        self.figure.tight_layout()
        self.canvas.draw()


if __name__ == '__main__':
    App().mainloop()