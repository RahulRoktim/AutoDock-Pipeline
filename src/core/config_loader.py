"""
config_loader.py

Loads and validates all project configuration files.
"""

from pathlib import Path
import yaml


class ConfigLoader:

    def __init__(self, config_directory="config"):

        self.config_directory = Path(config_directory)

        self.config = self._load_yaml("config.yaml")
        self.tools = self._load_yaml("tools.yaml")
        self.targets = self._load_yaml("targets.yaml")

    def _load_yaml(self, filename):

        file_path = self.config_directory / filename

        if not file_path.exists():

            raise FileNotFoundError(
                f"Configuration file not found:\n{file_path}"
            )

        with open(
            file_path,
            "r",
            encoding="utf-8",
        ) as file:

            return yaml.safe_load(file)

    def get(self):

        merged = dict(self.config)

        merged["tools"] = self.tools["tools"]
        merged["targets"] = self.targets

        return merged

    def get_tool(self, name):

        return self.tools["tools"][name]

    def get_target(self):

        return self.targets["targets"]["default"]

    def reload(self):

        self.__init__()