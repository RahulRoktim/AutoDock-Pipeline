from pathlib import Path
import shutil

from src.core.exceptions import (
    ValidationError,
    ToolNotFoundError,
)


class Validator:

    @staticmethod
    def file_exists(file_path):

        file_path = Path(file_path)

        if not file_path.exists():

            raise ValidationError(
                f"File not found:\n{file_path}"
            )

        return file_path

    @staticmethod
    def directory_exists(directory):

        directory = Path(directory)

        if not directory.exists():

            raise ValidationError(
                f"Directory not found:\n{directory}"
            )

        return directory

    @staticmethod
    def create_directory(directory):

        directory = Path(directory)

        directory.mkdir(
            parents=True,
            exist_ok=True,
        )

        return directory

    @staticmethod
    def executable_exists(executable):

        if Path(executable).exists():

            return True

        if shutil.which(executable):

            return True

        raise ToolNotFoundError(
            f"Executable not found:\n{executable}"
        )

    @staticmethod
    def validate_configuration(config):

        required_sections = [

            "project",
            "paths",
            "tools",
            "protein",
            "ligands",
            "docking",
            "reporting",

        ]

        missing = [

            section
            for section in required_sections
            if section not in config

        ]

        if missing:

            raise ValidationError(
                "Missing configuration sections:\n"
                + "\n".join(missing)
            )

        return True

    @staticmethod
    def validate_input_files(config):

        Validator.file_exists(
            config["paths"]["protein"]
        )

        Validator.file_exists(
            "data/ligands/compound_list.txt"
        )

        return True

    @staticmethod
    def validate_tools(config):

        tools = config["tools"]

        Validator.executable_exists(
            tools["vina"]["executable"]
        )

        Validator.executable_exists(
            tools["meeko"]["receptor_command"]
        )

        Validator.executable_exists(
            tools["meeko"]["ligand_command"]
        )

        if config["pocket_detection"]["enabled"]:

            Validator.executable_exists(
                tools["p2rank"]["executable"]
            )

        return True

    @staticmethod
    def validate_project(config):

        Validator.validate_configuration(config)

        Validator.validate_input_files(config)

        Validator.validate_tools(config)

        return True